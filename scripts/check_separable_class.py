"""Symbolic checks for the separable class g = w + q(t)/w + k(t), q = a b / t, k = c / t.

Checks (SymPy):
  1. Elimination identity: with E = t^2 q', D = t^2 k', L = t E^2 - a b D^2 equals t^5 (q'^2 - q k'^2), and
     E = t (ab)' - ab, D = t c' - c are polynomials.
  2. Degree formula: for generic integer coefficients, deg L = max{2(m+n)+1, m+n+2p} for a grid of (m, n, p);
     (1, 1, 2) gives 6.
  3. Stationarity: the stationary points of g with w != 0 satisfy w^2 = q and E + w D = 0.
  4. Zero eliminant, case 2: q = R^2, k = 2R + c0 gives q'^2 - q k'^2 = 0 and g = c0 + (w + R)^2 / w, with
     dg/dw = 1 - R^2/w^2 and dg/dt = 2 R' (w + R)/w.
  5. Example: R = (t-2)^2 + 1, c0 = 0, a = tR, b = R, c = 2tR (degrees (3, 2, 3)); L == 0 identically; on the box
     1 <= t <= 3, 1/2 <= w <= 2 the minimum of g is 4, attained only at (2, 1), and the minimum over the boundary
     is 9/2 (exact: minimum over each edge computed from the critical points of the restriction).

Usage: python -I scripts/check_separable_class.py   (SymPy >= 1.12)
"""
import random
import sympy as sp

t, w = sp.symbols("t w")
ok = True


def check(name, cond):
    global ok
    print(("PASS " if cond else "FAIL ") + name)
    ok = ok and bool(cond)


def poly(deg, rng):
    return sum(rng.randint(-9, 9) * t**i for i in range(deg)) + rng.choice([-3, -2, -1, 1, 2, 3]) * t**deg


rng = random.Random(20261210)

# 1 and 2
for (m, n, p) in [(1, 1, 2), (1, 1, 1), (2, 1, 2), (2, 2, 2), (1, 1, 3), (3, 2, 3), (2, 2, 4), (0, 1, 2)]:
    for rep in range(3):
        a, b, c = poly(m, rng), poly(n, rng), poly(p, rng)
        q, k = a * b / t, c / t
        E = sp.expand(t * sp.diff(a * b, t) - a * b)
        D = sp.expand(t * sp.diff(c, t) - c)
        check(f"(m,n,p)={(m,n,p)} rep {rep}: E = t^2 q'", sp.simplify(E - t**2 * sp.diff(q, t)) == 0)
        check(f"(m,n,p)={(m,n,p)} rep {rep}: D = t^2 k'", sp.simplify(D - t**2 * sp.diff(k, t)) == 0)
        L = sp.expand(t * E**2 - a * b * D**2)
        check(f"(m,n,p)={(m,n,p)} rep {rep}: L = t^5 (q'^2 - q k'^2)",
              sp.simplify(L - t**5 * (sp.diff(q, t)**2 - q * sp.diff(k, t)**2)) == 0)
        bound = max(2 * (m + n) + 1, m + n + 2 * p)
        dl = sp.Poly(L, t).degree() if L != 0 else -1
        print(f"     deg L = {dl}, bound {bound}")
        check(f"(m,n,p)={(m,n,p)} rep {rep}: deg L <= bound", dl <= bound)
        if 2 * (m + n) + 1 != m + n + 2 * p:
            check(f"(m,n,p)={(m,n,p)} rep {rep}: deg L = bound (generic, unequal terms)", dl == bound)

# 3
a, b, c = poly(1, rng), poly(1, rng), poly(2, rng)
q, k = a * b / t, c / t
g = w + q / w + k
gw, gt = sp.diff(g, w), sp.diff(g, t)
E = t**2 * sp.diff(q, t)
D = t**2 * sp.diff(k, t)
check("stationarity: w^2 g_w = w^2 - q", sp.simplify(w**2 * gw - (w**2 - q)) == 0)
check("stationarity: w t^2 g_t = E + w D", sp.simplify(w * t**2 * gt - (E + w * D)) == 0)

# 4
R = sp.Function("R")(t)
c0 = sp.Symbol("c0")
q, k = R**2, 2 * R + c0
check("case 2: q'^2 - q k'^2 = 0", sp.simplify(sp.diff(q, t)**2 - q * sp.diff(k, t)**2) == 0)
g = w + q / w + k
check("case 2: g = c0 + (w+R)^2/w", sp.simplify(g - (c0 + (w + R)**2 / w)) == 0)
check("case 2: g_w = 1 - R^2/w^2", sp.simplify(sp.diff(g, w) - (1 - R**2 / w**2)) == 0)
check("case 2: g_t = 2 R'(w+R)/w", sp.simplify(sp.diff(g, t) - 2 * sp.diff(R, t) * (w + R) / w) == 0)

# 5
R = (t - 2)**2 + 1
a, b, c = sp.expand(t * R), sp.expand(R), sp.expand(2 * t * R)
check("example degrees (3,2,3)", (sp.degree(a, t), sp.degree(b, t), sp.degree(c, t)) == (3, 2, 3))
q, k = a * b / t, c / t
check("example q = R^2, k = 2R", sp.simplify(q - R**2) == 0 and sp.simplify(k - 2 * R) == 0)
E = sp.expand(t * sp.diff(a * b, t) - a * b)
D = sp.expand(t * sp.diff(c, t) - c)
check("example L == 0", sp.expand(t * E**2 - a * b * D**2) == 0)
g = sp.together(w + q / w + k)
# interior stationary points
sol = sp.solve([sp.numer(sp.together(sp.diff(g, w))), sp.numer(sp.together(sp.diff(g, t)))], [t, w], dict=True)
inside = [s for s in sol if all(v.is_real for v in s.values()) and 1 < s[t] < 3 and sp.Rational(1, 2) < s[w] < 2]
print("     interior stationary points:", inside, [g.subs(s) for s in inside])
check("example: unique interior stationary point (2,1) with value 4",
      len(inside) == 1 and inside[0][t] == 2 and inside[0][w] == 1 and g.subs(inside[0]) == 4)


def edge_min(expr, var, lo, hi):
    cands = [lo, hi] + [r for r in sp.solve(sp.numer(sp.together(sp.diff(expr, var))), var)
                        if r.is_real and lo < r < hi]
    return min(sp.nsimplify(expr.subs(var, r)) for r in cands)


bmin = min(edge_min(g.subs(t, 1), w, sp.Rational(1, 2), 2), edge_min(g.subs(t, 3), w, sp.Rational(1, 2), 2),
           edge_min(g.subs(w, sp.Rational(1, 2)), t, 1, 3), edge_min(g.subs(w, 2), t, 1, 3))
print("     boundary minimum:", bmin)
check("example: boundary minimum 9/2 > 4", bmin == sp.Rational(9, 2))

print("ALL PASS" if ok else "SOME CHECKS FAILED")
