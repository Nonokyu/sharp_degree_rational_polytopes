"""check_rational_branch_degree.py

Second part of scripts/check_rational_branch.R. For every end point of family RB that the exact code (R/exact_q.R) reports at a
rational-branch two-face candidate (results/rational_branch_faces.csv, written by scripts/check_rational_branch.R),
this script recomputes the candidate independently in SymPy and determines its algebraic degree.

Per row:
  1. From the two active rows and S0, S1 it solves for pi = A (s0, s1) + c on the face plane in rational arithmetic,
     and forms d_1 = C1 (pi_11 - s1), d_0 = C0 (pi_01 - s0) = delta_a + theta_a0 (1 - s0) + theta_a1 (1 - s1).
  2. It forms phi_1, phi_0, chi, E, D and L = t E^2 - phi_1 phi_0 D^2 (Section 2.2 of the paper) and factors L over Q.
  3. Among the real roots t > 0, t != 1 with phi_1(t) != 0, phi_0/(t phi_1) > 0, E(t) != 0 and
     eta = -phi_0 D/(t E) > 0, it finds the one whose value f = phi_1 eta + phi_0/(t eta) + chi/t lies in the
     enclosure reported by the exact code (after subtracting RD); the comparison is made at 60 digits.
  4. The value is M = F(t) with F a rational function over Q. Its minimal polynomial is the irreducible factor of
     Res_t(p(t), z Fden(t) - Fnum(t)) that vanishes at M, where p is the irreducible factor of L with p(t) = 0.
Output: results/rational_branch_degree.csv (degree of L, degree of p, degree of M, the minimal polynomial of M).
Requires SymPy (run inside the venv). Usage: python -I scripts/check_rational_branch_degree.py
"""
import csv
import sys

import sympy as sp

t, z = sp.symbols("t z")
PREC = 60


def qvec(s):
    return [sp.Rational(x) for x in s.split()]


def analyse(row):
    gi, gj = qvec(row["g_i"]), qvec(row["g_j"])
    bi, bj = sp.Rational(row["b_i"]), sp.Rational(row["b_j"])
    S0, S1 = qvec(row["S0"]), qvec(row["S1"])
    C1, C0, rd = sp.Rational(row["C1"]), sp.Rational(row["C0"]), sp.Rational(row["rd"])
    lo, hi = sp.Rational(row["value_lo"]) - rd, sp.Rational(row["value_hi"]) - rd
    M4 = sp.Matrix([S0, S1, gi, gj])
    if M4.det() == 0:
        return {"error": "S is not a coordinate system on the face plane"}
    Mi = M4.inv()
    s0, s1 = sp.symbols("s0 s1")
    pi = Mi * sp.Matrix([s0, s1, bi, bj])
    d1 = sp.expand(C1 * (pi[3] - s1))
    d0 = sp.expand(C0 * (pi[1] - s0))
    # d_a = delta_a + theta_a0 (1 - s0) + theta_a1 (1 - s1)
    def coef(d):
        th0, th1 = -d.coeff(s0, 1), -d.coeff(s1, 1)
        return d.subs({s0: 1, s1: 1}), th0, th1
    de1, t10, t11 = coef(d1)
    de0, t00, t01 = coef(d0)
    g1, g0 = t10 * t + t11, t00 * t + t01
    phi1 = sp.expand(de1 + g1)
    phi0 = sp.expand(-(t * de0 + g0))
    chi = sp.expand(-t * (t * de1 + g1) + de0 + g0)
    pp = sp.expand(phi1 * phi0)
    E = sp.expand(t * sp.diff(pp, t) - pp)
    D = sp.expand(t * sp.diff(chi, t) - chi)
    L = sp.Poly(sp.expand(t * E**2 - pp * D**2), t)
    if L.is_zero:
        return {"error": "L == 0"}
    eta = sp.together(-phi0 * D / (t * E))
    F = sp.together(phi1 * eta + phi0 / (t * eta) + chi / t)
    Fn, Fd = sp.fraction(sp.cancel(F))
    out = None
    for p, _mult in sp.factor_list(L.as_expr(), t)[1]:
        P = sp.Poly(p, t)
        for rt in P.real_roots():
            tv = sp.N(rt, PREC)
            if tv <= 0 or abs(tv - 1) < sp.Float(10) ** (-PREC + 10):
                continue
            ev = lambda e: sp.N(e.subs(t, rt), PREC)
            p1, p0, Ev = ev(phi1), ev(phi0), ev(E)
            if abs(p1) < 1e-40 or p0 / (tv * p1) <= 0 or abs(Ev) < 1e-40:
                continue
            etav = ev(eta)
            if etav <= 0:
                continue
            val = sp.N(Fn.subs(t, rt) / Fd.subs(t, rt), PREC)
            if sp.N(lo, PREC) - sp.Float(10) ** (-30) <= val <= sp.N(hi, PREC) + sp.Float(10) ** (-30):
                # minimal polynomial of the value
                res = sp.Poly(sp.resultant(P.as_expr(), z * Fd - Fn, t), z)
                mp = None
                for fz, _m in sp.factor_list(res.as_expr(), z)[1]:
                    if abs(sp.N(fz.subs(z, val), PREC)) < sp.Float(10) ** (-25) * max(1, max(abs(sp.N(c, 20)) for c in sp.Poly(fz, z).all_coeffs())):
                        cand = sp.Poly(fz, z)
                        if mp is None or cand.degree() < mp.degree():
                            mp = cand
                if out is not None:
                    return {"error": "two roots match the enclosure"}
                out = {"deg_L": L.degree(), "deg_t": P.degree(), "deg_value": mp.degree() if mp is not None else -1,
                       "t": str(sp.N(rt, 20)), "eta": str(sp.N(etav, 20)), "value_minus_rd": str(sp.N(val, 25)),
                       "enclosure_mid_minus_rd": str(sp.N((lo + hi) / 2, 25)),
                       "minpoly_t": str(P.as_expr()), "minpoly_value": str(mp.as_expr()) if mp is not None else ""}
    return out if out is not None else {"error": "no root matches the enclosure"}


def main():
    rows = list(csv.DictReader(open("results/rational_branch_faces.csv")))
    res = []
    for r in rows:
        a = analyse(r)
        a.update({"id": r["id"], "end": r["end"], "rows": r["row_i"] + "," + r["row_j"]})
        res.append(a)
    keys = ["id", "end", "rows", "deg_L", "deg_t", "deg_value", "t", "eta", "value_minus_rd", "enclosure_mid_minus_rd",
            "minpoly_t", "minpoly_value", "error"]
    with open("results/rational_branch_degree.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for a in res:
            w.writerow({k: a.get(k, "") for k in keys})
    ok = [a for a in res if "error" not in a]
    print(f"rational-branch end points: {len(res)}; recomputed in SymPy and matched to the exact enclosure: {len(ok)}")
    for a in res:
        if "error" in a:
            print("  ERROR", a["id"], a["end"], a["error"])
    from collections import Counter
    print("degree of L:", dict(sorted(Counter(a["deg_L"] for a in ok).items())))
    print("degree of the minimal polynomial of t:", dict(sorted(Counter(a["deg_t"] for a in ok).items())))
    print("algebraic degree of the optimal value:", dict(sorted(Counter(a["deg_value"] for a in ok).items())))
    print("face rows:", dict(Counter(a["rows"] for a in ok)))
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")


if __name__ == "__main__":
    main()
