"""scip_general.py

Independent comparator for R/enum_general.R: the global solver SCIP on a polynomial formulation of
    max / min  f(x) = (s_0 - s_1) { d_1 / (s_1 (1 - s_1)) + d_0 / (s_0 (1 - s_0)) }   over  {x : G x <= h},
for affine s_0, s_1, d_0, d_1 (Section 2 of the paper). It shares no code with the enumeration.

Formulation. Variables x (with the box [lb, ub] read off the rows of G that have a single nonzero entry),
s_a in [0, 1], d_a, q_a in [0, 1/4], u_a in [-kappa, kappa] and the objective variable F:
    s_a = affine(x),  d_a = affine(x),  q_a = s_a - s_a^2,  u_a q_a = d_a   (a = 0, 1),   F = (s_0 - s_1)(u_0 + u_1).
kappa is the constant of (G3), |d_a| <= kappa s_a (1 - s_a) on X, supplied with the problem; under (G3) u_a =
d_a / q_a satisfies the bound wherever q_a > 0. At a singular point (q_a = 0, d_a = 0) u_a is free in [-kappa, kappa]
and s_0 = s_1, so F = 0 there: the formulation computes the extreme values of the continuous extension fbar.

Input: a JSON file {"problems": [{"id", "G" (list of rows), "h", "s0", "s1", "d0", "d1" (each [const, coefs...]),
"lb", "ub", "kappa"}, ...]} written by scripts/check_enum_general.R. Output: CSV with one row per problem:
id, lower_status, lower_primal, lower_dual, lower_secs, upper_status, upper_primal, upper_dual, upper_secs.
The dual bound is the valid outer bound, up to SCIP's floating-point and feasibility tolerances.

Usage (inside the venv with pyscipopt): python -I scripts/scip_general.py IN_JSON OUT_CSV [--maxtime SECONDS] [--shard k/n] [--feastol F] [--reps R] [--rep-below S] [--skip N] [--take M] [--diag 1]
--reps R solves every end point R times and adds, per end point, the median wall-clock time of optimize(), the median
of SCIP's own solving time, and the numbers of branch-and-bound nodes, LP iterations and LPs of the last run.
--rep-below S repeats an end point only if its first run took less than S seconds of wall-clock time (default:
always repeat). --skip N skips the first N problems (after --shard), to continue an interrupted run into another file; --take M
keeps only the next M problems.
--feastol sets numerics/feastol and numerics/dualfeastol (SCIP default 1e-6), as in scripts/proj_scip.py.
--diag 1 adds, per end point, diagnostics of the best primal solution: the largest violation max_i (G_i x - h_i) of
the rows of X (all rows, including the bounds), and f(x) evaluated directly from s_a(x), d_a(x) in exact rational
arithmetic at the floating-point x (columns *_viol, *_fx). If f(x) exceeds the true maximum over X, then x is not
in X; the difference between the primal value and f(x) is the error carried by the auxiliary variables.
"""
from fractions import Fraction
import csv
import json
import sys
import time

from pyscipopt import Model, quicksum


def diagnose(pb, xv):
    """largest row violation and exact f at the floating-point point xv (None if f is undefined there)"""
    X = [Fraction(v) for v in xv]
    viol = max(sum(Fraction(c) * X[j] for j, c in enumerate(row) if c != 0) - Fraction(rhs) for row, rhs in zip(pb["G"], pb["h"]))
    aff = lambda cf: Fraction(cf[0]) + sum(Fraction(c) * X[j] for j, c in enumerate(cf[1:]) if c != 0)
    s0, s1, d0, d1 = aff(pb["s0"]), aff(pb["s1"]), aff(pb["d0"]), aff(pb["d1"])
    den1, den0 = s1 * (1 - s1), s0 * (1 - s0)
    if den1 == 0 or den0 == 0:
        fx = Fraction(0) if s0 == s1 else None
    else:
        fx = (s0 - s1) * (d1 / den1 + d0 / den0)
    return float(viol), (float(fx) if fx is not None else float("nan"))


def solve(pb, sense, maxtime, feastol=None, diag=False):
    M = Model()
    M.hideOutput()
    M.setParam("limits/time", maxtime)
    M.setParam("parallel/maxnthreads", 1)
    if feastol is not None:
        M.setParam("numerics/feastol", feastol)
        M.setParam("numerics/dualfeastol", feastol)
    N = len(pb["lb"])
    x = [M.addVar(f"x{j}", lb=pb["lb"][j], ub=pb["ub"][j]) for j in range(N)]
    for row, rhs in zip(pb["G"], pb["h"]):
        if sum(1 for c in row if c != 0) > 1:               # single-entry rows are the variable bounds
            M.addCons(quicksum(c * x[j] for j, c in enumerate(row) if c != 0) <= rhs)
    aff = lambda cf: cf[0] + quicksum(c * x[j] for j, c in enumerate(cf[1:]) if c != 0)
    kap = float(pb["kappa"])
    s, d, q, u = {}, {}, {}, {}
    for a in (0, 1):
        s[a] = M.addVar(f"s{a}", lb=0, ub=1)
        d[a] = M.addVar(f"d{a}", lb=-kap / 4, ub=kap / 4)
        q[a] = M.addVar(f"q{a}", lb=0, ub=0.25)
        u[a] = M.addVar(f"u{a}", lb=-kap, ub=kap)
        M.addCons(s[a] == aff(pb[f"s{a}"]))
        M.addCons(d[a] == aff(pb[f"d{a}"]))
        M.addCons(q[a] == s[a] - s[a] * s[a])
        M.addCons(u[a] * q[a] == d[a])
    F = M.addVar("F", lb=-2 * kap, ub=2 * kap)
    M.addCons(F == (s[0] - s[1]) * (u[0] + u[1]))
    M.setObjective(F, "minimize" if sense == "lower" else "maximize")
    t0 = time.monotonic()
    try:
        M.optimize()
    except Exception as err:                                # e.g. an error of the LP solver; recorded, not hidden
        return dict(status="error: " + type(err).__name__, primal=float("nan"), dual=float("nan"), secs=round(time.monotonic() - t0, 2),
                    wall=time.monotonic() - t0, solving=float("nan"), nodes=-1, lpiter=-1, lps=-1)
    secs = time.monotonic() - t0
    primal = M.getObjVal() if M.getNSols() > 0 else float("nan")
    out = dict(status=M.getStatus(), primal=primal, dual=M.getDualbound(), secs=round(secs, 2), wall=secs, solving=M.getSolvingTime(),
               nodes=M.getNTotalNodes(), lpiter=M.getNLPIterations(), lps=M.getNLPs())
    if diag:
        if M.getNSols() > 0:
            sol = M.getBestSol()
            out["viol"], out["fx"] = diagnose(pb, [sol[v] for v in x])
        else:
            out["viol"], out["fx"] = float("nan"), float("nan")
    return out


def main():
    inp, out = sys.argv[1], sys.argv[2]
    opts = dict(zip(sys.argv[3::2], sys.argv[4::2]))
    maxtime = float(opts.get("--maxtime", 60))
    feastol = float(opts["--feastol"]) if "--feastol" in opts else None
    pbs = json.load(open(inp))["problems"]
    if "--shard" in opts:
        k, n = (int(v) for v in opts["--shard"].split("/"))
        pbs = [p for i, p in enumerate(pbs) if i % n == k]
    reps = int(opts.get("--reps", 1))
    below = float(opts.get("--rep-below", "inf"))
    pbs = pbs[int(opts.get("--skip", 0)):]
    if "--take" in opts:
        pbs = pbs[:int(opts["--take"])]
    work = "--reps" in opts
    diag = opts.get("--diag", "0") == "1"
    head = ["id", "lower_status", "lower_primal", "lower_dual", "lower_secs", "upper_status", "upper_primal", "upper_dual", "upper_secs"]
    if work:                                                # wall and SCIP solving time (median over the repetitions), work of the last run
        head += [f"{e}_{k}" for e in ("lower", "upper") for k in ("wall", "solving", "nodes", "lpiter", "lps")]
    if diag:
        head += [f"{e}_{k}" for e in ("lower", "upper") for k in ("viol", "fx")]
    med = lambda v: sorted(v)[len(v) // 2]
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        for pb in pbs:
            runs = {}
            for e in ("lower", "upper"):
                r = [solve(pb, e, maxtime, feastol, diag)]
                if r[0]["wall"] < below:
                    r += [solve(pb, e, maxtime, feastol, diag) for _ in range(reps - 1)]
                runs[e] = r
            lo, up = runs["lower"][-1], runs["upper"][-1]
            row = [pb["id"], lo["status"], repr(lo["primal"]), repr(lo["dual"]), lo["secs"], up["status"], repr(up["primal"]), repr(up["dual"]), up["secs"]]
            if work:
                for e in ("lower", "upper"):
                    r = runs[e]
                    row += [repr(med([x["wall"] for x in r])), repr(med([x["solving"] for x in r])), r[-1]["nodes"], r[-1]["lpiter"], r[-1]["lps"]]
            if diag:
                for e in ("lower", "upper"):
                    row += [repr(runs[e][-1]["viol"]), repr(runs[e][-1]["fx"])]
            w.writerow(row)
            f.flush()
            print(pb["id"], lo["status"], up["status"], round(lo["wall"] + up["wall"], 3), flush=True)


if __name__ == "__main__":
    main()
