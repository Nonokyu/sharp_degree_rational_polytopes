"""control.py -- supervisor of the timed runs on a shared server. The R worker is experiments/scripts/worker.R; the tightened
round (tol "tight") is never skipped because of a round-1 time limit.

Timed tasks run one at a time on one pinned core, and only while no other user is active:
  * idle: the CPU time of processes of other users (all uids but ours, from /proc) stays below --idle-cpu cores for
    --idle-secs seconds, and no GPU compute process of another user exists and GPU utilization is 0;
  * then our untimed jobs (process groups listed in --untimed-pgids) are stopped (SIGSTOP), a sentinel computation is
    run and compared with its baseline (first window: median of five runs), and timed tasks are run;
  * interference: other-user CPU above --busy-cpu cores (mean over 3 s) or a GPU process/utilization appears. The
    running task is killed and requeued, the window is closed, untimed jobs are resumed (SIGCONT);
  * a sentinel is repeated every --sentinel-every seconds within a window and when a window closes; results are
    written only when they are enclosed by two good sentinels (deviation at most --sentinel-tol from the baseline);
    otherwise their tasks are requeued.
Every result line carries the window id, the sentinel ratio, and the largest other-user CPU seen during the task.
Resumable: tasks whose task_id is already in --out are skipped.

Usage (from the project root, inside the environment):
  python3 -I experiments/scripts/control.py --tasks T.jsonl --out O.jsonl --core 47 [--untimed-pgids F] [--log L]
"""
import argparse
import json, math
import os
import queue
import signal
import subprocess
import sys
import threading
import time

HZ = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100
MYUID = os.getuid()


class Monitor(threading.Thread):
    """samples every second: CPU of processes of other users (cores) and GPU activity of others"""

    def __init__(self, gpu_every=5):
        super().__init__(daemon=True)
        self.prev = {}
        self.hist = []                      # (time, other_cores)
        self.gpu_busy = False
        self.gpu_every = gpu_every
        self.lock = threading.Lock()
        self.has_proc = os.path.isdir("/proc/self")

    def other_ticks(self):
        tot = {}
        for d in os.listdir("/proc"):
            if not d.isdigit():
                continue
            try:
                if os.stat("/proc/" + d).st_uid == MYUID:
                    continue
                with open(f"/proc/{d}/stat") as f:
                    st = f.read()
                fl = st[st.rfind(")") + 2:].split()
                tot[d] = int(fl[11]) + int(fl[12])           # utime + stime
            except (FileNotFoundError, ProcessLookupError, PermissionError, ValueError, IndexError):
                continue
        return tot

    def gpu(self):
        try:
            apps = subprocess.run(["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader"], capture_output=True, text=True, timeout=20).stdout.split()
            util = subprocess.run(["nvidia-smi", "--query-gpu=utilization.gpu", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=20).stdout.split()
        except (FileNotFoundError, subprocess.TimeoutExpired):
            return False
        others = []
        for p in apps:
            try:
                if os.stat("/proc/" + p.strip()).st_uid != MYUID:
                    others.append(p)
            except FileNotFoundError:
                pass
        return bool(others) or any(u.strip() not in ("0", "") for u in util)

    def run(self):
        t_prev = time.monotonic()
        self.prev = self.other_ticks() if self.has_proc else {}
        k = 0
        while True:
            time.sleep(1.0)
            now = time.monotonic()
            cores = 0.0
            if self.has_proc:
                cur = self.other_ticks()
                dt = sum(max(0, v - self.prev.get(p, v if p not in self.prev else 0)) for p, v in cur.items() if p in self.prev)
                new = sum(v for p, v in cur.items() if p not in self.prev)       # processes started within the second
                cores = (dt + min(new, HZ * (now - t_prev))) / HZ / (now - t_prev)
                self.prev = cur
            if k % self.gpu_every == 0:
                g = self.gpu()
                with self.lock:
                    self.gpu_busy = g
            with self.lock:
                self.hist.append((now, cores))
                self.hist = self.hist[-600:]
            t_prev = now
            k += 1

    def mean_cores(self, secs):
        with self.lock:
            now = time.monotonic()
            v = [c for t, c in self.hist if t >= now - secs]
        return (sum(v) / len(v)) if v else None

    def max_since(self, t0):
        with self.lock:
            v = [c for t, c in self.hist if t >= t0]
        return max(v) if v else 0.0

    def busy_gpu(self):
        with self.lock:
            return self.gpu_busy


class Worker:
    def __init__(self, cmd, core, log):
        self.cmd, self.core, self.log = cmd, core, log
        self.p = None
        self.q = queue.Queue()

    def start(self):
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", GOTO_NUM_THREADS="1")
        pre = ["taskset", "-c", str(self.core)] if self.core is not None and os.path.exists("/usr/bin/taskset") else []
        self.p = subprocess.Popen(pre + self.cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=open(self.log, "a"),
                                  text=True, bufsize=1, env=env, start_new_session=True)
        self.q = queue.Queue()
        threading.Thread(target=self._reader, args=(self.p, self.q), daemon=True).start()

    @staticmethod
    def _reader(p, q):
        for line in p.stdout:
            q.put(line.rstrip("\n"))
        q.put(None)

    def wait_ready(self, timeout=900):
        t0 = time.monotonic()
        while time.monotonic() - t0 < timeout:
            try:
                line = self.q.get(timeout=1)
            except queue.Empty:
                continue
            if line is None:
                raise RuntimeError("worker died during start-up: " + " ".join(self.cmd))
            if line.startswith("READY"):
                return
        raise RuntimeError("worker start-up timed out")

    def alive(self):
        return self.p is not None and self.p.poll() is None

    def kill(self):
        if self.p is not None and self.p.poll() is None:
            try:
                os.killpg(self.p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            self.p.wait()
        self.p = None

    def send(self, task):
        self.p.stdin.write(json.dumps(task) + "\n")
        self.p.stdin.flush()


def signal_untimed(path, sig):
    if not path or not os.path.exists(path):
        return
    for line in open(path):
        line = line.strip()
        if line.isdigit():
            try:
                os.killpg(int(line), sig)
            except (ProcessLookupError, PermissionError):
                pass


SLOW_ONLY = False


def dev(ratio):
    """Deviation of a sentinel ratio from the baseline: two-sided by default, slowdowns only with --sentinel-slow-only."""
    return (ratio - 1) if SLOW_ONLY else abs(ratio - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tasks", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--core", type=int, default=None)
    ap.add_argument("--untimed-pgids", default="")
    ap.add_argument("--log", default="control.log")
    ap.add_argument("--idle-cpu", type=float, default=0.10)
    ap.add_argument("--busy-cpu", type=float, default=0.25)
    ap.add_argument("--idle-secs", type=float, default=60)
    ap.add_argument("--timeout", type=float, default=720)
    ap.add_argument("--sentinel-every", type=float, default=1800)
    ap.add_argument("--sentinel-tol", type=float, default=0.05)
    ap.add_argument("--sentinel-slow-only", action="store_true",
                    help="reject only sentinels slower than the baseline by more than the tolerance")
    ap.add_argument("--steal-peers", default="", help="comma-separated cores of the run: every block is claimed before it "
                    "is run (directory claims/<block> beside the cores' result folders), a block claimed by another core is skipped, "
                    "and a core without pending blocks takes over unclaimed pending blocks of the core with most left")
    ap.add_argument("--idle-total", type=float, default=0, help="blocked design: a window opens only if other users use "
                    "fewer than IDLE_TOTAL - n cores, n = number of cores of this run in a window, this one included (slot files "
                    "active/c<core> beside the cores' result folders); 0: the fixed limit --idle-cpu")
    ap.add_argument("--worker-rule", default="", help="MAXW:TOTAL: a block may start only if "
                    "the cores of this run in a window, this one included, number at most min(MAXW, floor(TOTAL - L)), L = mean "
                    "load of other users over --idle-secs; checked before every block (a running block is completed); uses "
                    "the slot files of --idle-total, which it implies")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--scip-json", nargs=2, default=["experiments/instances/scip_X.json", "experiments/instances/scip_T.json"])
    ap.add_argument("--max-tasks", type=int, default=0)
    ap.add_argument("--scip-x0", default="", help="scip_X0.json (SCIP-X without projection)")
    ap.add_argument("--blocked", action="store_true", help="blocked design: tasks grouped by their field 'block'")
    ap.add_argument("--ignore-gpu", action="store_true", help="do not treat GPU activity as interference (formal runs: GPUs of other users are busy throughout; their host CPU load is measured)")
    a = ap.parse_args()
    if a.worker_rule:
        a.maxw, a.total = (float(v) for v in a.worker_rule.split(":"))
        a.idle_total = a.idle_total or a.total
    global SLOW_ONLY
    SLOW_ONLY = a.sentinel_slow_only
    gpu_busy = (lambda: False) if a.ignore_gpu else None

    logf = open(a.log, "a")

    def log(*m):
        logf.write(time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in m) + "\n")
        logf.flush()

    tasks = [json.loads(l) for l in open(a.tasks) if l.strip()]
    done = set()
    if os.path.exists(a.out):
        done = {json.loads(l)["task_id"] for l in open(a.out) if l.strip()}
    pending = [t for t in tasks if t["task_id"] not in done]
    if a.max_tasks:
        pending = pending[:a.max_tasks]
    log("start:", len(tasks), "tasks,", len(done), "done,", len(pending), "pending; core", a.core, "host", os.uname().nodename)
    base_path = os.path.join(os.path.dirname(a.out), "sentinel_baseline.json")
    baseline = json.load(open(base_path))["sentinel"] if os.path.exists(base_path) else None
    wlog = open(os.path.join(os.path.dirname(a.out), "windows.jsonl"), "a")

    mon = Monitor()
    mon.start()
    wR = Worker([a.rscript, "experiments/scripts/worker.R"], a.core, a.log + ".R.err")
    wP = Worker([a.python, "-I", "experiments/scripts/scip_task.py", "worker"] + a.scip_json + ([a.scip_x0] if a.scip_x0 else []),
                a.core, a.log + ".py.err")
    out = open(a.out, "a")
    interrupts = {}

    def ensure(w):
        if not w.alive():
            w.start()
            w.wait_ready()

    def run_one(w, task, check_interference=True):
        """returns (result or None, reason) ; reason in ok, interference, timeout, died"""
        t0 = time.monotonic()
        w.send(task)
        while True:
            try:
                line = w.q.get(timeout=1)
            except queue.Empty:
                line = ""
            if line is None:
                return None, "died", t0
            if line.startswith("RESULT "):
                return json.loads(line[7:]), "ok", t0
            el = time.monotonic() - t0
            if check_interference:
                m = mon.mean_cores(3)
                if (m is not None and m > a.busy_cpu) or (gpu_busy or mon.busy_gpu)():
                    w.kill()
                    return None, "interference", t0
            if el > task.get("timeout", a.timeout):
                w.kill()
                return None, "timeout", t0

    def sentinel():
        try:
            ensure(wR)          # the R worker may have been killed by an interference (fixed after an earlier crash)
        except RuntimeError:
            return None
        r, why, _ = run_one(wR, {"task_id": "sentinel", "id": "", "method": "SENTINEL"})
        return r["sentinel"] if r else None

    def idle_now():
        m = mon.mean_cores(a.idle_secs)
        full = len(mon.hist) >= a.idle_secs
        return full and m is not None and m < a.idle_cpu and not (gpu_busy or mon.busy_gpu)()

    if a.blocked:
        return run_blocked(a, log, tasks, done, out, wlog, base_path, baseline, mon, wR, wP, ensure, run_one, sentinel, idle_now)
    window = 0
    while pending:
        # ---- wait for an idle period (untimed jobs run meanwhile)
        signal_untimed(a.untimed_pgids, signal.SIGCONT)
        try:
            ensure(wR)
            ensure(wP)
        except RuntimeError as e:
            log("worker start failed:", e)
            time.sleep(30)
            continue
        while not idle_now():
            time.sleep(5)
        signal_untimed(a.untimed_pgids, signal.SIGSTOP)
        time.sleep(3)
        window += 1
        log("window", window, "opened; other cores (60 s mean)", round(mon.mean_cores(60) or 0, 3))
        if baseline is None:
            vals = [sentinel() for _ in range(5)]
            if any(v is None for v in vals):
                log("baseline sentinel interrupted")
                continue
            baseline = sorted(vals)[2]
            json.dump({"sentinel": baseline, "runs": vals, "time": time.strftime("%Y-%m-%d %H:%M:%S")}, open(base_path, "w"))
            log("sentinel baseline", baseline, vals)
        s = sentinel()
        ratio = (s / baseline) if s else None
        wlog.write(json.dumps({"window": window, "event": "open", "time": time.time(), "sentinel": s, "ratio": ratio}) + "\n")
        wlog.flush()
        if ratio is None or dev(ratio) > a.sentinel_tol:
            log("window", window, "rejected by sentinel", s, ratio)
            time.sleep(120)
            continue
        t_sent = time.monotonic()
        since_sentinel = []                                  # results of this window since the last good sentinel
        reason = "done"
        while pending:
            if time.monotonic() - t_sent > a.sentinel_every:
                s = sentinel()
                r2 = (s / baseline) if s else None
                wlog.write(json.dumps({"window": window, "event": "check", "time": time.time(), "sentinel": s, "ratio": r2}) + "\n")
                wlog.flush()
                if r2 is None or dev(r2) > a.sentinel_tol:
                    log("sentinel drift", s, r2, "- requeue", len(since_sentinel), "results")
                    pending = [x["task"] for x in since_sentinel] + pending
                    since_sentinel = []
                    reason = "sentinel"
                    break
                for x in since_sentinel:
                    out.write(json.dumps(x["res"]) + "\n")
                out.flush()
                since_sentinel = []
                t_sent, ratio = time.monotonic(), r2
            task = pending[0]
            w = wP if task["method"].startswith("SCIP") else wR
            try:
                ensure(w)
            except RuntimeError as e:
                log("worker restart failed", e)
                reason = "worker"
                break
            res, why, t0 = run_one(w, task)
            if why == "interference":
                interrupts[task["task_id"]] = interrupts.get(task["task_id"], 0) + 1
                log("interference during", task["task_id"], "(", interrupts[task["task_id"]], ")")
                reason = "interference"
                break
            pending.pop(0)
            if res is None:
                res = {"task_id": task["task_id"], "id": task["id"], "method": task["method"], "status": why,
                       "total_median": time.monotonic() - t0}
                if why == "died":
                    log("worker died on", task["task_id"])
            res.update(window=window, sentinel_ratio=ratio, other_cores_max=mon.max_since(t0), interrupted=interrupts.get(task["task_id"], 0),
                       wall_controller=time.monotonic() - t0, host=os.uname().nodename, core=a.core,
                       ended=time.strftime("%Y-%m-%d %H:%M:%S"), tol=task.get("tol"))
            since_sentinel.append({"task": task, "res": res})
        # close the window: results since the last good sentinel are kept only if a closing sentinel is good
        if since_sentinel and reason in ("done", "interference", "worker"):
            if reason == "interference":
                while not idle_now():
                    time.sleep(5)
            s = sentinel()
            r3 = (s / baseline) if s else None
            wlog.write(json.dumps({"window": window, "event": "close", "time": time.time(), "sentinel": s, "ratio": r3, "reason": reason}) + "\n")
            wlog.flush()
            if r3 is not None and dev(r3) <= a.sentinel_tol:
                for x in since_sentinel:
                    out.write(json.dumps(x["res"]) + "\n")
                out.flush()
            else:
                log("closing sentinel failed", s, r3, "- requeue", len(since_sentinel))
                pending = [x["task"] for x in since_sentinel] + pending
        log("window", window, "closed:", reason, "; pending", len(pending))
    signal_untimed(a.untimed_pgids, signal.SIGCONT)
    for w in (wR, wP):
        if w.alive():
            w.send({"cmd": "quit"})
    log("all tasks done")


def over_limit(res):
    """did a round-1 result exceed the time limit? (then the method is not run again on this instance)"""
    if res.get("status") == "timeout":
        return True
    return any(isinstance(res.get(e), dict) and res[e].get("status") == "timelimit" for e in ("lower", "upper"))


def run_blocked(a, log, tasks, done, out, wlog, base_path, baseline, mon, wR, wP, ensure, run_one, sentinel, idle_now):
    """Blocked design. A block (one instance, all its methods in the stored random order) is the unit of
    scheduling and of rejection: an interference during a block discards the results of the whole block, which is run
    again from its first task; sentinels are run only between blocks, and the blocks since the last good sentinel are
    requeued when a sentinel fails. In rounds >= 2 a method that exceeded the limit in round 1 on the same instance is
    not run; a line with status "skipped_r1_limit" is written instead."""
    blocks, order = {}, []
    for t in tasks:
        if t["block"] not in blocks:
            blocks[t["block"]] = []
            order.append(t["block"])
        blocks[t["block"]].append(t)
    for b in blocks.values():
        b.sort(key=lambda t: t["pos"])
    pending = [b for b in order if not any(t["task_id"] in done for t in blocks[b])]
    if a.max_tasks:
        pending = pending[:a.max_tasks]
    r1 = {}                                                  # (id, method) -> round-1 result (written or buffered)
    if os.path.exists(a.out):
        for l in open(a.out):
            if l.strip():
                x = json.loads(l)
                if x.get("round") == 1:
                    r1[(x["id"], x["method"])] = x
    log("blocked design:", len(blocks), "blocks,", len(pending), "pending")
    peers = [int(x) for x in a.steal_peers.split(",") if x.strip()]
    if peers and not a.tasks.endswith("_c%d.jsonl" % a.core):
        raise SystemExit("--steal-peers needs a task list named ..._c<core>.jsonl (peers' lists beside it)")
    tdir = os.path.dirname(os.path.dirname(os.path.abspath(a.out)))          # experiments/results/timed
    cdir = os.path.join(tdir, "claims")
    if peers:
        os.makedirs(cdir, exist_ok=True)

    def owner(b):
        try:
            return open(os.path.join(cdir, b, "owner")).read().strip()
        except FileNotFoundError:
            return None

    def claim(b):
        """True if this core owns block b (claimed now or earlier); atomic through mkdir."""
        if not peers:
            return True
        try:
            os.mkdir(os.path.join(cdir, b))
        except FileExistsError:
            return owner(b) == str(a.core)
        with open(os.path.join(cdir, b, "owner"), "w") as f:
            f.write(str(a.core))
        return True

    def steal():
        """Take over one pending block of the peer with most pending blocks; False if there is none."""
        if not peers:
            return False
        mine = set()
        if os.path.exists(a.out):
            mine = {json.loads(l)["task_id"] for l in open(a.out) if l.strip()}
        best = None
        for p in peers:
            if p == a.core:
                continue
            tp, op = a.tasks.replace("_c%d.jsonl" % a.core, "_c%d.jsonl" % p), os.path.join(tdir, "c%d" % p, "out.jsonl")
            bl = {}
            for l in open(tp):
                if l.strip():
                    t = json.loads(l)
                    bl.setdefault(t["block"], []).append(t)
            dn = {json.loads(l)["task_id"] for l in open(op) if l.strip()} if os.path.exists(op) else set()
            pend = [b for b in bl if not any(t["task_id"] in dn or t["task_id"] in mine for t in bl[b])
                    and owner(b) in (None, str(a.core)) and b not in blocks]
            if pend and (best is None or len(pend) > len(best[1])):
                best = (p, pend, bl, op)
        if best is None:
            return False
        p, pend, bl, op = best
        for b in reversed(pend):
            if claim(b):
                blocks[b] = sorted(bl[b], key=lambda t: t["pos"])
                iid = blocks[b][0]["id"]
                for l in open(op):
                    if l.strip():
                        x = json.loads(l)
                        if x.get("round") == 1 and x["id"] == iid:
                            r1.setdefault((x["id"], x["method"]), x)
                pending.append(b)
                log("took over block", b, "from core", p, "(", len(pend), "pending there )")
                return True
        return False
    interrupts = {}
    adir = os.path.join(tdir, "active")
    slot = os.path.join(adir, "c%s" % a.core)
    if a.idle_total:
        os.makedirs(adir, exist_ok=True)

    def live_slots():
        n = 0
        for f in os.listdir(adir):
            try:
                pid = int(open(os.path.join(adir, f)).read().strip() or 0)
                os.kill(pid, 0)
                n += 1
            except (ValueError, ProcessLookupError, FileNotFoundError, PermissionError):
                pass
        return n

    def fits():
        """slot held: other users below IDLE_TOTAL minus the cores of this run in a window (this one included); with
        --worker-rule: cores of this run (this one included) <= min(MAXW, floor(TOTAL - L))"""
        m = mon.mean_cores(a.idle_secs)
        full = len(mon.hist) >= a.idle_secs
        if not full or m is None or (mon.busy_gpu() if not a.ignore_gpu else False):
            return False
        if a.worker_rule:
            return live_slots() <= min(a.maxw, max(0.0, math.floor(a.total - m)))
        return m < a.idle_total - live_slots()

    def release():
        if a.idle_total:
            try:
                os.remove(slot)
            except FileNotFoundError:
                pass

    def acquire():
        """wait until a window may open; with --idle-total, hold a slot from then until release()"""
        if not a.idle_total:
            while not idle_now():
                time.sleep(5)
            return
        while True:
            with open(slot, "w") as f:
                f.write(str(os.getpid()))
            if fits():
                return
            release()
            time.sleep(5)

    by_n = None                                              # per-n baselines (PROTOCOL_TIMED_RUN): {"1": b1, ..., "4": b4}
    if os.path.exists(base_path):
        by_n = json.load(open(base_path)).get("by_n")

    def bl():
        """baseline at the current number of cores of this run in a window (this one included), else the fixed one"""
        if by_n and a.idle_total:
            n = str(min(4, max(1, live_slots())))
            return by_n[n], int(n)
        return baseline, None

    window = 0
    while pending or steal():
        signal_untimed(a.untimed_pgids, signal.SIGCONT)
        try:
            ensure(wR)
            ensure(wP)
        except RuntimeError as e:
            log("worker start failed:", e)
            time.sleep(30)
            continue
        acquire()
        signal_untimed(a.untimed_pgids, signal.SIGSTOP)
        time.sleep(3)
        window += 1
        log("window", window, "opened; other cores (60 s mean)", round(mon.mean_cores(60) or 0, 3),
            "; cores of this run in a window", live_slots() if a.idle_total else "-")
        if baseline is None:
            vals = [sentinel() for _ in range(5)]
            if any(v is None for v in vals):
                log("baseline sentinel interrupted")
                release()
                continue
            baseline = sorted(vals)[2]
            json.dump({"sentinel": baseline, "runs": vals, "time": time.strftime("%Y-%m-%d %H:%M:%S")}, open(base_path, "w"))
            log("sentinel baseline", baseline, vals)
        s = sentinel()
        b_, n_ = bl()
        ratio = (s / b_) if s else None
        wlog.write(json.dumps({"window": window, "event": "open", "time": time.time(), "sentinel": s, "ratio": ratio, "n": n_, "baseline": b_}) + "\n")
        wlog.flush()
        if ratio is None or dev(ratio) > a.sentinel_tol:
            log("window", window, "rejected by sentinel", s, ratio)
            release()
            time.sleep(120)
            continue
        t_sent = time.monotonic()
        since = []                                           # (block, [results]) since the last good sentinel
        reason = "done"

        def commit():
            for _, rs in since:
                for x in rs:
                    out.write(json.dumps(x) + "\n")
            out.flush()

        def requeue():
            nonlocal pending
            for _, rs in since:
                for x in rs:
                    if x.get("round") == 1:
                        r1.pop((x["id"], x["method"]), None)
            pending = [b for b, _ in since] + pending

        while pending or steal():
            if time.monotonic() - t_sent > a.sentinel_every:
                s = sentinel()
                b_, n_ = bl()
                r2 = (s / b_) if s else None
                wlog.write(json.dumps({"window": window, "event": "check", "time": time.time(), "sentinel": s, "ratio": r2, "n": n_, "baseline": b_}) + "\n")
                wlog.flush()
                if r2 is None or dev(r2) > a.sentinel_tol:
                    log("sentinel drift", s, r2, "- requeue", len(since), "blocks")
                    requeue()
                    since = []
                    reason = "sentinel"
                    break
                commit()
                since = []
                t_sent, ratio = time.monotonic(), r2
            if a.worker_rule and not fits():
                log("worker rule: no new block (other cores", round(mon.mean_cores(a.idle_secs) or 0, 3), "; cores of this run", live_slots(), ")")
                reason = "load"
                break
            blk_load, blk_workers = mon.mean_cores(a.idle_secs), (live_slots() if a.idle_total else None)
            blk_start = time.strftime("%Y-%m-%d %H:%M:%S")
            b = pending[0]
            if not claim(b):
                log("block", b, "claimed by core", owner(b), "- skipped")
                pending.pop(0)
                continue
            results, broken = [], None
            for task in blocks[b]:
                base = dict(round=task["round"], block=b, pos=task["pos"])
                if task["round"] > 1 and task.get("tol") != "tight" and (task["id"], task["method"]) in r1 and over_limit(r1[(task["id"], task["method"])]):
                    results.append(dict(task_id=task["task_id"], id=task["id"], method=task["method"], status="skipped_r1_limit",
                                        window=window, tol=task.get("tol"), **base))
                    continue
                w = wP if task["method"].startswith("SCIP") else wR
                try:
                    ensure(w)
                except RuntimeError as e:
                    log("worker restart failed", e)
                    broken = "worker"
                    break
                res, why, t0 = run_one(w, task)
                if why == "interference":
                    interrupts[b] = interrupts.get(b, 0) + 1
                    log("interference during", task["task_id"], "block", b, "(", interrupts[b], ") - block discarded")
                    broken = "interference"
                    break
                if res is None:
                    res = {"task_id": task["task_id"], "id": task["id"], "method": task["method"], "status": why,
                           "total_median": time.monotonic() - t0}
                    if why == "died":
                        log("worker died on", task["task_id"])
                res.update(window=window, sentinel_ratio=ratio, ext_load_block_start=blk_load, workers_block_start=blk_workers, block_started=blk_start, other_cores_max=mon.max_since(t0), interrupted=interrupts.get(b, 0),
                           wall_controller=time.monotonic() - t0, host=os.uname().nodename, core=a.core,
                           ended=time.strftime("%Y-%m-%d %H:%M:%S"), tol=task.get("tol"), limit=task.get("limit"), **base)
                results.append(res)
            if broken:
                reason = broken
                break
            pending.pop(0)
            for x in results:
                if x["round"] == 1:
                    r1[(x["id"], x["method"])] = x
            since.append((b, results))
        if since and reason in ("done", "interference", "worker", "load"):
            if reason == "interference":
                while not (fits() if a.idle_total else idle_now()):
                    time.sleep(5)
            s = sentinel()
            b_, n_ = bl()
            r3 = (s / b_) if s else None
            wlog.write(json.dumps({"window": window, "event": "close", "time": time.time(), "sentinel": s, "ratio": r3, "reason": reason, "n": n_, "baseline": b_}) + "\n")
            wlog.flush()
            if r3 is not None and dev(r3) <= a.sentinel_tol:
                commit()
            else:
                log("closing sentinel failed", s, r3, "- requeue", len(since), "blocks")
                requeue()
        log("window", window, "closed:", reason, "; pending blocks", len(pending))
        release()
    signal_untimed(a.untimed_pgids, signal.SIGCONT)
    for w in (wR, wP):
        if w.alive():
            w.send({"cmd": "quit"})
    log("all blocks done")


if __name__ == "__main__":
    main()
