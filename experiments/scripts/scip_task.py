"""scip_task.py -- SCIP runs of the formal experiments.

Formulation (identical for SCIP-X and SCIP-T; only the polytope and the variable box differ):
    variables x in [lb, ub] (box from exact linear programs over the polytope, rounded outward),
    s_a in [0, 1], d_a in [-kappa/4, kappa/4], q_a in [0, 1/4], u_a in [-kappa, kappa], F in [-2 kappa, 2 kappa];
    s_a = s_a(x), d_a = d_a(x), q_a = s_a - s_a^2, u_a q_a = d_a  (a = 0, 1),  F = (s_0 - s_1)(u_0 + u_1);
    optimize F.  kappa is the constant of (G3) of the instance (experiments/scripts/generate_instances.R, prepare).
For SCIP-X the polytope is X = {x : G x <= h}; for SCIP-T it is T(X) in its exact H-representation, x = (s0, s1, d0, d1).

Settings: default = SCIP defaults with numerics/feastol 1e-6, numerics/dualfeastol 1e-7, limits/gap 0,
limits/absgap 0, parallel/maxnthreads 1, randomization/randomseedshift 0 (all set explicitly); tight = the same with
feastol = dualfeastol = 1e-9. Time limit per end point 300 s (600 s per instance). Times are wall-clock
(time.monotonic) of model construction and of optimize(), per end point; total = construction + both solves.
The preprocessing that produced the input (kappa, variable box, for SCIP-T the H-representation of T(X)) is timed
separately in R as the tasks PRE-X and PRE-T (experiments/scripts/tasks.R). CPU time of all repetitions and the
peak resident memory of the worker process are recorded, as for the R methods.
Repetitions as for the enumeration: first run t; t < 1 s: 7 runs, 1 s <= t < 30 s: 3, else 1; median reported.
Blocked design: SCIP-X0 is SCIP-X with kappa0 (no projection; JSON_X0 = scip_X0.json); tasks may carry
"limit" (time limit per end point, 90 s) and "rule": "blocked" (3 runs if t < 1 s, else 1).

Diagnostics of the best primal solution x^ (last repetition): the largest violation of the rows of the polytope
(exact rational arithmetic at the floating-point x^), exact f(x^) (None at a singular point or outside the regular
set), residuals of the equations defining s_a, d_a, q_a, u_a and F, the primal and dual bounds and the gap.

Modes:
    python scip_task.py worker JSON_X JSON_T [JSON_X0] read tasks (JSON lines: {"task_id","id","method","tol"}) from
                                                       stdin, write one "RESULT {...}" line per task (timed runs)
    python scip_task.py batch JSON_X JSON_T TASKS OUT [workers]   untimed runs in parallel (multiprocessing)
    python scip_task.py params OUTDIR                  write the full parameter sets of both settings
"""
from fractions import Fraction
import json
import os
import statistics
import sys
import time

from pyscipopt import Model, quicksum

MAXTIME = 300.0
SETTINGS = {"default": {"numerics/feastol": 1e-6, "numerics/dualfeastol": 1e-7},
            "tight": {"numerics/feastol": 1e-9, "numerics/dualfeastol": 1e-9}}
COMMON = {"limits/gap": 0.0, "limits/absgap": 0.0, "parallel/maxnthreads": 1, "randomization/randomseedshift": 0}


def build(pb, sense, tol, limit=MAXTIME):
    M = Model()
    M.hideOutput()
    M.setParam("limits/time", limit)
    for k, v in {**COMMON, **SETTINGS[tol]}.items():
        M.setParam(k, v)
    N = len(pb["lb"])
    x = [M.addVar(f"x{j}", lb=pb["lb"][j], ub=pb["ub"][j]) for j in range(N)]
    for row, rhs in zip(pb["G"], pb["h"]):
        # every row is kept: the box is rounded outward, so single-entry rows are not implied by it
        if sum(1 for c in row if c != 0) > 1:
            M.addCons(quicksum(c * x[j] for j, c in enumerate(row) if c != 0) <= rhs)
        else:
            j = next(j for j, c in enumerate(row) if c != 0)
            M.addCons(row[j] * x[j] <= rhs)
    aff = lambda cf: cf[0] + quicksum(c * x[j] for j, c in enumerate(cf[1:]) if c != 0)
    kap = float(pb["kappa"])
    V = {"x": x}
    for a in (0, 1):
        s = M.addVar(f"s{a}", lb=0, ub=1)
        d = M.addVar(f"d{a}", lb=-kap / 4, ub=kap / 4)
        q = M.addVar(f"q{a}", lb=0, ub=0.25)
        u = M.addVar(f"u{a}", lb=-kap, ub=kap)
        M.addCons(s == aff(pb[f"s{a}"]))
        M.addCons(d == aff(pb[f"d{a}"]))
        M.addCons(q == s - s * s)
        M.addCons(u * q == d)
        V[f"s{a}"], V[f"d{a}"], V[f"q{a}"], V[f"u{a}"] = s, d, q, u
    F = M.addVar("F", lb=-2 * kap, ub=2 * kap)
    M.addCons(F == (V["s0"] - V["s1"]) * (V["u0"] + V["u1"]))
    V["F"] = F
    M.setObjective(F, "minimize" if sense == "lower" else "maximize")
    return M, V


def diagnose(pb, M, V):
    sol = M.getBestSol()
    xv = [sol[v] for v in V["x"]]
    X = [Fraction(v) for v in xv]
    viol = max(sum(Fraction(c) * X[j] for j, c in enumerate(row) if c != 0) - Fraction(rhs) for row, rhs in zip(pb["G"], pb["h"]))
    box = max(max(Fraction(pb["lb"][j]) - X[j], X[j] - Fraction(pb["ub"][j])) for j in range(len(X)))
    affq = lambda cf: Fraction(cf[0]) + sum(Fraction(c) * X[j] for j, c in enumerate(cf[1:]) if c != 0)
    s0, s1, d0, d1 = (affq(pb[k]) for k in ("s0", "s1", "d0", "d1"))
    den1, den0 = s1 * (1 - s1), s0 * (1 - s0)
    if den1 > 0 and den0 > 0:
        fx = float((s0 - s1) * (d1 / den1 + d0 / den0))
    elif s0 == s1 and (s0 == 0 or s0 == 1):
        fx = 0.0
    else:
        fx = None                                           # outside the regular set: not evaluated
    g = {k: sol[v] for k, v in V.items() if k != "x"}
    aff = lambda cf: cf[0] + sum(c * xv[j] for j, c in enumerate(cf[1:]) if c != 0)
    res_aff = max(abs(g[f"s{a}"] - aff(pb[f"s{a}"])) for a in (0, 1))
    res_aff = max(res_aff, max(abs(g[f"d{a}"] - aff(pb[f"d{a}"])) for a in (0, 1)))
    res_quad = max(abs(g[f"q{a}"] - (g[f"s{a}"] - g[f"s{a}"] ** 2)) for a in (0, 1))
    res_bil = max(abs(g[f"u{a}"] * g[f"q{a}"] - g[f"d{a}"]) for a in (0, 1))
    res_F = abs(g["F"] - (g["s0"] - g["s1"]) * (g["u0"] + g["u1"]))
    return dict(viol=float(viol), box_viol=float(box), fx=fx, res_aff=res_aff, res_quad=res_quad, res_bil=res_bil, res_F=res_F,
                x=xv)


def solve_end(pb, sense, tol, diag, limit=MAXTIME):
    t0 = time.monotonic()
    M, V = build(pb, sense, tol, limit)
    t1 = time.monotonic()
    try:
        M.optimize()
        err = None
    except Exception as e:                                  # e.g. an error of the LP solver: recorded, not hidden
        err = "error: " + type(e).__name__
    t2 = time.monotonic()
    out = dict(build=t1 - t0, solve=t2 - t1)
    if err is not None:
        out.update(status=err, primal=None, dual=None, gap=None, nodes=None)
        return out
    nsol = M.getNSols()
    out.update(status=M.getStatus(), primal=M.getObjVal() if nsol > 0 else None, dual=M.getDualbound(), gap=M.getGap(),
               nodes=M.getNTotalNodes(), lpiter=M.getNLPIterations(), scip_solving=M.getSolvingTime())
    if diag and nsol > 0:
        out.update(diagnose(pb, M, V))
    return out


def peak_reset():
    """reset the peak resident set size of this process (Linux), as peak_reset() in tasks.R"""
    try:
        with open("/proc/self/clear_refs", "w") as f:
            f.write("5")
    except OSError:
        pass


def peak_rss_mb():
    """VmHWM of this process in MiB (Linux), as peak_rss_mb() in tasks.R; None elsewhere"""
    try:
        for line in open("/proc/self/status"):
            if line.startswith("VmHWM"):
                return int(line.split()[1]) / 1024
    except OSError:
        pass
    return None


def n_reps(t, rule="protocol"):
    if rule == "blocked":                                   # blocked design: repetition across rounds
        return 3 if t < 1 else 1
    return 7 if t < 1 else (3 if t < 30 else 1)


def run_task(pb, tol, limit=MAXTIME, rule="protocol"):
    def once(diag):
        lo = solve_end(pb, "lower", tol, diag, limit)
        up = solve_end(pb, "upper", tol, diag, limit)
        return lo, up, lo["build"] + lo["solve"] + up["build"] + up["solve"]
    peak_reset()
    c0 = time.process_time()
    runs = [once(True)]
    ok = all(r["status"] == "optimal" for r in runs[0][:2])
    n = n_reps(runs[0][2], rule) if ok else 1
    while len(runs) < n:
        runs.append(once(False))
    tots = [r[2] for r in runs]
    cpu = time.process_time() - c0
    lo, up, _ = runs[0]                                     # diagnostics and values: first run (all runs are identical in
    res = dict(status="ok", reps=len(runs), limit_per_end=limit, total_median=statistics.median(tots), total_all=tots,   # outcome: fixed seed)
               build_median=statistics.median([r[0]["build"] + r[1]["build"] for r in runs]),
               solve_median=statistics.median([r[0]["solve"] + r[1]["solve"] for r in runs]),
               lower=lo, upper=up,
               cpu_all_reps=cpu, peak_rss_mb=peak_rss_mb(),
               same_values=all(r[0].get("primal") == lo.get("primal") and r[1].get("primal") == up.get("primal") for r in runs))
    return res


def load(path):
    return {p["id"]: p for p in json.load(open(path))["problems"]}


def main():
    mode = sys.argv[1]
    if mode == "params":
        os.makedirs(sys.argv[2], exist_ok=True)
        for tol in SETTINGS:
            M, _ = build({"lb": [0], "ub": [1], "G": [], "h": [], "s0": [0.5, 0], "s1": [0.5, 0], "d0": [0, 0], "d1": [0, 0], "kappa": 1}, "upper", tol)
            M.writeParams(os.path.join(sys.argv[2], f"scip_{tol}.set"), onlychanged=False)
        print("SCIP", Model().version())
        return
    PX, PT = load(sys.argv[2]), load(sys.argv[3])
    PX0 = load(sys.argv[4]) if mode == "worker" and len(sys.argv) > 4 else {}
    pick = lambda t: {"SCIP-X": PX, "SCIP-T": PT, "SCIP-X0": PX0}[t["method"]][t["id"]]
    if mode == "worker":
        warm = next(iter(PX.values()))
        run_task(warm, "default")                           # warm-up, not recorded
        print("READY", flush=True)
        for line in sys.stdin:
            t = json.loads(line)
            if t.get("cmd") == "quit":
                break
            r = run_task(pick(t), t["tol"], t.get("limit", MAXTIME), t.get("rule", "protocol"))
            r.update(task_id=t["task_id"], id=t["id"], method=t["method"], tol=t["tol"])
            print("RESULT " + json.dumps(r), flush=True)
    elif mode == "batch":
        import multiprocessing as mp
        tasks = [json.loads(l) for l in open(sys.argv[4]) if l.strip()]
        done = set()
        if os.path.exists(sys.argv[5]):
            done = {json.loads(l)["task_id"] for l in open(sys.argv[5]) if l.strip()}
        tasks = [t for t in tasks if t["task_id"] not in done]
        nw = int(sys.argv[6]) if len(sys.argv) > 6 else 4
        with mp.Pool(nw) as pool, open(sys.argv[5], "a") as f:
            for r in pool.imap_unordered(_batch_one, [(t, pick(t)) for t in tasks]):
                f.write(json.dumps(r) + "\n")
                f.flush()


def _batch_one(arg):
    t, pb = arg
    r = run_task(pb, t["tol"])
    r.update(task_id=t["task_id"], id=t["id"], method=t["method"], tol=t["tol"], host=os.uname().nodename)
    return r


if __name__ == "__main__":
    main()
