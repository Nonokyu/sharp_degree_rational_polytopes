"""calibrate.py -- pilot phase B of experiments/PROTOCOL_TIMED_RUN.md under the load rules of the timed run.
For every core and every n = 1..4: calibrate.R (warm-up, then 9 sentinels, each the median of three runs of the
worker.R sentinel) on a group of n cores at once, the core itself included. A group starts only when the 60-s mean
load of other users L satisfies n <= min(4, floor(8 - L)) (the worker rule), and is discarded and repeated if the
3-s mean load of other users exceeds 8 cores while it runs (the interference rule). Groups: n = 4 {all}; n = 3 the
four groups of three cores; n = 2 two disjoint pairs; n = 1 each core alone; every core of a group is recorded.
Output: experiments/results/pilot/phaseB3.txt (phaseB2.txt: first attempt, two cores without output, kept). A group is
also repeated if a core gives no result line (stderr in phaseB3.err). Usage (server, project root, environment as in launch.sh):
    python3 -I experiments/scripts/calibrate.py 47 44 41 38"""
import itertools, math, os, subprocess, sys, time

sys.path.insert(0, os.path.join(os.getcwd(), "experiments", "scripts"))
from control import Monitor                                   # noqa: E402  (same load measurement as the controller)

cores = [int(c) for c in sys.argv[1:]]
assert len(cores) == 4
groups = [cores] + [list(g) for g in itertools.combinations(cores, 3)] + [cores[:2], cores[2:]] + [[c] for c in cores]
O = "experiments/results/pilot/phaseB3.txt"
E = open("experiments/results/pilot/phaseB3.err", "a")
env = dict(os.environ, DPB_INST="experiments/instances")
mon = Monitor()
mon.start()


def log(s):
    with open(O, "a") as f:
        f.write(s + "\n")


while len(mon.hist) < 60:
    time.sleep(1)
for g in groups:
    n, tries = len(g), 0
    while True:
        while True:
            L = mon.mean_cores(60)
            if L is not None and n <= min(4, max(0, math.floor(8 - L))):
                break
            time.sleep(5)
        tries += 1
        t0 = time.monotonic()
        log("# %s n=%d cores %s attempt %d; other users (60-s mean) %.2f" % (time.strftime("%Y-%m-%d %H:%M:%S"), n, g, tries, L))
        ps = [subprocess.Popen(["taskset", "-c", str(c), "Rscript", "experiments/scripts/calibrate.R"], env=dict(env, CORE=str(c)),
                               stdout=subprocess.PIPE, stderr=E, text=True) for c in g]
        bad = False
        while any(p.poll() is None for p in ps):
            m = mon.mean_cores(3)
            if m is not None and m > 8:
                bad = True
            time.sleep(1)
        outs = [p.stdout.read().strip() for p in ps]
        mx = mon.max_since(t0)
        if bad:
            log("#   discarded: other users above 8 cores (3-s mean; max 1-s sample %.1f)" % mx)
            continue
        miss = [c for c, o in zip(g, outs) if not o.startswith("core %d: sentinel median" % c)]
        if miss:
            log("#   repeated: no result from cores %s (exit codes %s)" % (miss, [p.returncode for p in ps]))
            time.sleep(10)
            continue
        for o in outs:
            log("n=%d %s" % (n, o))
        log("#   accepted; max 1-s load of other users %.1f" % mx)
        break
log("# %s done" % time.strftime("%Y-%m-%d %H:%M:%S"))
