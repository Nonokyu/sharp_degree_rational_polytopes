"""proj_scip.py

Confidence-region projection for M(Gamma = Inf, Lambda_A, Lambda_Y; e) with SCIP.
The observed alphabet is (A, Y, W*): 8 cells p[z, w], z in {00, 01, 10, 11}, w in {0, 1} (Lemma L2: under M0 with
Gamma = Inf only W* matters). Each task gives a box [l, h] for every cell (for example simultaneous Clopper-Pearson
intervals); sum(p) = 1 is imposed. With l == h, the problem is the fixed-p identification problem (a sharpness check
against EXQ).

Formulation in joint masses (all polynomial):
  n_z = p[z,0] + p[z,1],  R_z = p[z,1] = P(W* = 1, z),  m_z = P(U = 1, z)
  M0 (L1):   R_z <= m_z <= n_z
  Lambda_Y:  R_{a1} m_{a0} <= LY R_{a0} m_{a1}  and  R_{a0} m_{a1} <= LY R_{a1} m_{a0}      (sigma_z = R_z / m_z)
  Lambda_A:  same_y pairs (0y, 1y), both directions, with LA
  C3e:       e M1 <= M1A <= (1 - e) M1,   e (1 - M1) <= n_1 - M1A <= (1 - e)(1 - M1),
             M1 = sum m_z, M1A = m_10 + m_11, n_1 = n_10 + n_11
  objective: psi = M1 (g11 - g01) + (1 - M1)(g10 - g00), with g_au = P(Y = 1 | A = a, U = u) given by
             g_a1 (m_a0 + m_a1) = m_a1   and   g_a0 (n_a - m_a0 - m_a1) = n_a1 - m_a1,  g in [0, 1].
The relaxation includes the closure points U == 1 (m = n) and, if some R_z can be 0, U == 0. At those points the
objective is the closure value (the free g multiplies a zero weight), so the bounds refer to the closure of the
identified set, as in EXQ.

Reported per task and sense: SCIP status, primal value, dual bound, time. The DUAL bound is the valid outer bound
(up to SCIP's floating-point and feasibility tolerances).

J = 16 mode: if the task has columns l_<z>_<jk>, h_<z>_<jk> (jk in 00 01 10 11 = (W1, W2)),
the observed alphabet is (A, Y, W1, W2) and the Gamma band is imposed in product form:
  G_lo p[z,10] p[z,01] <= p[z,11] (m_z - R_z) <= G_hi p[z,10] p[z,01],   R_z = p[z,01] + p[z,10] + p[z,11]
(columns G_lo, G_hi; G_hi = Inf drops the upper row). This equals the omega_z band when the cells are positive and
is the model definition otherwise.

Usage (inside the venv with pyscipopt):
    python -I scripts/proj_scip.py TASKS_CSV OUT_CSV [--maxtime SECONDS] [--shard k/n] [--feastol F]
--feastol sets numerics/feastol (default SCIP 1e-6); also sets numerics/dualfeastol.
TASKS_CSV columns: task, LY, LA, pairs, e, and l_<z><w>, h_<z><w> for z in 00 01 10 11, w in 0 1;
optional plo_<z>, phi_<z> (a per-z pi box, used for the fixed-p comparison on the frozen benchmark).
"""
import math
import sys
import time

import pandas as pd
from pyscipopt import Model, quicksum, log

Z = ["00", "01", "10", "11"]


JK = ["00", "01", "10", "11"]


def solve(t, sense, maxtime, feastol=None):
    M = Model()
    M.hideOutput()
    M.setParam("limits/time", maxtime)
    M.setParam("parallel/maxnthreads", 1)
    if feastol is not None:
        M.setParam("numerics/feastol", feastol)
        M.setParam("numerics/dualfeastol", feastol)
    j16 = "l_00_00" in t.index
    if j16:
        p = {(z, jk): M.addVar(f"p_{z}_{jk}", lb=float(t[f"l_{z}_{jk}"]), ub=float(t[f"h_{z}_{jk}"])) for z in Z for jk in JK}
        M.addCons(quicksum(p.values()) == 1)
        n = {z: quicksum(p[z, jk] for jk in JK) for z in Z}
        R = {z: p[z, "01"] + p[z, "10"] + p[z, "11"] for z in Z}
        # Optional finite-sample likelihood-ratio region: KL(phat || p) <= kl_c, with kl_c = x / (2N) and
        # x = multChernoff::criticalValue(16, N, alpha) (Guo & Richardson). The box l, h must then be the implied
        # per-cell bounds kl(phat_j || p_j) <= kl_c (valid, since merging cells cannot increase KL). The row is
        # scaled by 1 / kl_c.
        if "kl_c" in t.index and not pd.isna(t["kl_c"]):
            klc = float(t["kl_c"])
            terms = [float(t[f"phat_{z}_{jk}"]) * (math.log(float(t[f"phat_{z}_{jk}"])) - log(p[z, jk]))
                     for z in Z for jk in JK if float(t[f"phat_{z}_{jk}"]) > 0]
            M.addCons(quicksum(terms) * (1.0 / klc) <= 1.0)
    else:
        p = {(z, w): M.addVar(f"p_{z}{w}", lb=float(t[f"l_{z}{w}"]), ub=float(t[f"h_{z}{w}"])) for z in Z for w in (0, 1)}
        M.addCons(quicksum(p.values()) == 1)
        n = {z: p[z, 0] + p[z, 1] for z in Z}
        R = {z: p[z, 1] for z in Z}
    m = {z: M.addVar(f"m_{z}", lb=0, ub=1) for z in Z}
    # Constant row scaling: bilinear rows in small strata have coefficients of the order of SCIP's absolute
    # feasibility tolerance (1e-6), which made them nearly inactive. Each row is multiplied by a positive constant
    # 1/scale computed from the box upper bounds; this leaves the feasible set unchanged.
    if j16:
        ub = {k: float(t[f"h_{k[0]}_{k[1]}"]) for k in p}
        ubn = {z: sum(ub[z, jk] for jk in JK) for z in Z}
        ubR = {z: ub[z, "01"] + ub[z, "10"] + ub[z, "11"] for z in Z}
    else:
        ub = {k: float(t[f"h_{k[0]}{k[1]}"]) for k in p}
        ubn = {z: ub[z, 0] + ub[z, 1] for z in Z}
        ubR = {z: ub[z, 1] for z in Z}
    def sc(x):
        return 1.0 / x if x > 0 else 1.0
    if j16:
        glo, ghi = float(t["G_lo"]), float(t["G_hi"])
        for z in Z:
            k = sc(ub[z, "10"] * ub[z, "01"] + ub[z, "11"] * ubn[z])
            if glo > 0:
                M.addCons(k * glo * p[z, "10"] * p[z, "01"] <= k * p[z, "11"] * (m[z] - R[z]))
            if math.isfinite(ghi):
                M.addCons(k * p[z, "11"] * (m[z] - R[z]) <= k * ghi * p[z, "10"] * p[z, "01"])
    for z in Z:
        M.addCons(m[z] >= R[z])
        M.addCons(m[z] <= n[z])
        if f"plo_{z}" in t and not pd.isna(t[f"plo_{z}"]):   # optional per-z pi box (fixed-p use only: plo n <= m <= phi n)
            M.addCons(m[z] >= float(t[f"plo_{z}"]) * n[z])
            M.addCons(m[z] <= float(t[f"phi_{z}"]) * n[z])
    LY, LA, e = float(t["LY"]), float(t["LA"]), float(t["e"])
    def ratio(i, j, L):  # sigma_i / sigma_j <= L  <=>  R_i m_j <= L R_j m_i
        k = sc(ubR[i] * ubn[j] + L * ubR[j] * ubn[i])
        M.addCons(k * R[i] * m[j] <= k * L * R[j] * m[i])
    if math.isfinite(LY):
        for a in "01":
            ratio(a + "1", a + "0", LY); ratio(a + "0", a + "1", LY)
    if math.isfinite(LA):
        prs = [("00", "10"), ("01", "11")] if t["pairs"] == "same_y" else [(i, j) for i in ("00", "01") for j in ("10", "11")]
        for i, j in prs:
            ratio(j, i, LA); ratio(i, j, LA)
    M1 = quicksum(m.values()); M1A = m["10"] + m["11"]; n1 = n["10"] + n["11"]
    M.addCons(e * M1 <= M1A); M.addCons(M1A <= (1 - e) * M1)
    M.addCons(e * (1 - M1) <= n1 - M1A); M.addCons(n1 - M1A <= (1 - e) * (1 - M1))
    g = {}
    for a in "01":
        g[a, 1] = M.addVar(f"g_{a}1", lb=0, ub=1); g[a, 0] = M.addVar(f"g_{a}0", lb=0, ub=1)
        ma = m[a + "0"] + m[a + "1"]; na = n[a + "0"] + n[a + "1"]
        M.addCons(g[a, 1] * ma == m[a + "1"])
        M.addCons(g[a, 0] * (na - ma) == n[a + "1"] - m[a + "1"])
    psi = M.addVar("psi", lb=-1, ub=1)
    M.addCons(psi == M1 * (g["1", 1] - g["0", 1]) + (1 - M1) * (g["1", 0] - g["0", 0]))
    M.setObjective(psi, "minimize" if sense == "lower" else "maximize")
    t0 = time.monotonic(); M.optimize(); secs = time.monotonic() - t0
    st = M.getStatus()
    primal = M.getObjVal() if M.getNSols() > 0 else float("nan")
    dual = M.getDualbound()
    return dict(status=st, primal=primal, dual=dual, secs=round(secs, 2))


def main():
    tasks, out_csv = sys.argv[1], sys.argv[2]
    opts = dict(zip(sys.argv[3::2], sys.argv[4::2]))
    maxtime = float(opts.get("--maxtime", 60))
    feastol = float(opts["--feastol"]) if "--feastol" in opts else None
    shard, nsh = map(int, opts.get("--shard", "0/1").split("/"))
    T = pd.read_csv(tasks)
    T = T.iloc[[i for i in range(len(T)) if i % nsh == shard]]
    out = []
    for _, t in T.iterrows():
        rec = dict(task=t["task"])
        for sense in ("lower", "upper"):
            try:
                r = solve(t, sense, maxtime, feastol)
            except Exception as exc:
                r = dict(status=f"error: {type(exc).__name__}: {exc}"[:200], primal=float("nan"), dual=float("nan"), secs=float("nan"))
            rec.update({f"{sense}_{k}": v for k, v in r.items()})
        out.append(rec)
        print(rec, flush=True)
    pd.DataFrame(out).to_csv(out_csv, index=False)


if __name__ == "__main__":
    main()
