"""check_degree_six_face.py

Exact verification of an instance in which the optimal value is attained ONLY at a candidate of type (iii) of
Theorem 2 (a regular stationary point in the relative interior of a two-dimensional face) and is an algebraic
number of degree exactly six. The instance was found by a numerical search over small integer
coefficients; nothing from the search is used here.

Instance (N = 2, coordinates x = (s_0, s_1), S = identity):
  X = { (s_0, s_1) : 5/4 <= (1 - s_0)/(1 - s_1) <= 2,  1/2 <= s_0/s_1 <= 4/5 },
      the quadrilateral with vertices (1/6, 1/3), (4/9, 5/9), (2/3, 5/6), (1/3, 2/3);
  d_1 = 3 s_0 + 3 s_1 - 4,   d_0 = 3 - 4 s_0 - s_1.
With t = (1 - s_0)/(1 - s_1) and eta = s_0/s_1 (Section 2.2 of the paper):
  phi_1 = -(3t + 1),  phi_0 = -(2t + 1),  chi = t^2 + 7t - 1,  E = 6t^2 - 1,  D = t^2 + 1,
  L = t E^2 - phi_1 phi_0 D^2 = -6t^6 + 31t^5 - 13t^4 - 22t^3 - 8t^2 - 4t - 1.
Argument checked here (the analytic steps are in Web Appendix B of the supplement):
  a. the vertices and (G1)-(G4); the coefficients delta_a, theta_ab; the polynomials above; the normal form
     f = phi_1 eta + phi_0/(t eta) + chi/t as an exact identity at rational points of X;
  b. on X, t is in [5/4, 2] and eta in [1/2, 4/5]; phi_1, phi_0 < 0 there, so for fixed t
     f <= h(t) = chi/t - 2 sqrt(phi_1 phi_0 / t), with equality iff eta^2 = phi_0/(t phi_1) = (2t+1)/(t(3t+1));
     this eta lies strictly between 1/2 and 4/5 for every t in [5/4, 2];
  c. t^2 h'(t) = D - E/sqrt(q) with q = phi_1 phi_0/t, D, E > 0 on [5/4, 2], hence sign h' = sign(D^2 q - E^2)
     = sign(-L); L(5/4) < 0 < L(2), and L has exactly one root t* in (5/4, 2) (Sturm). So max_X f = h(t*), attained
     only at the interior point (t*, eta*) of X;
  d. at t*, sqrt(q) = E/D, so the maximum is M = chi/t - 2E/D, a root of R(z) = Res_t(L, z t D - (chi D - 2 t E));
     R has degree six and is irreducible over Q (irreducible modulo a prime that does not divide its leading
     coefficient). Hence [Q(M) : Q] = 6;
  e. a grid search on X with f evaluated from its definition stays below M and comes close to it;
  f. causal realisation with d_a scaled by 1/100 (binary A and Y, all four cells 1/4): cells nonnegative and
     e-positivity with e = 1/20 at the four vertices (all quantities are affine or linear-fractional and monotone).
Two computations: pure Python (fractions.Fraction) and, if SymPy is installed, a cross-check.
Run from the project root: python3 -I scripts/check_degree_six_face.py   (exits non-zero on failure)
"""
from fractions import Fraction as Fr
from math import gcd, sqrt
from functools import reduce

# ---- polynomials in u with Fraction coefficients, ascending order ----
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p
def add(p, q):
    n = max(len(p), len(q)); return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])
def mul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] += a * b
    return trim(r)
def scal(c, p): return trim([c * a for a in p])
def der(p): return trim([i * a for i, a in enumerate(p)][1:] or [Fr(0)])
def ev(p, x): 
    v = Fr(0)
    for a in reversed(p): v = v * x + a
    return v


F = Fr
ok = True
def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name); ok = ok and bool(cond)

# ---- the instance ----
T1, T2, H1, H2 = F(5, 4), F(2), F(1, 2), F(4, 5)
def d1f(s0, s1): return 3 * s0 + 3 * s1 - 4
def d0f(s0, s1): return 3 - 4 * s0 - s1
def f_def(s0, s1):                                   # the objective from its definition (eq. (1) of the paper)
    return (s0 - s1) * (d1f(s0, s1) / (s1 * (1 - s1)) + d0f(s0, s1) / (s0 * (1 - s0)))
def point(t, eta):                                   # (s0, s1) from (t, eta), eq. (recon) of the paper
    s1 = (t - 1) / (t - eta); return eta * s1, s1
V = [point(t, e) for t in (T1, T2) for e in (H1, H2)]
check("a. vertices are (1/6,1/3), (4/9,5/9), (1/3,2/3), (2/3,5/6)", V == [(F(1, 6), F(1, 3)), (F(4, 9), F(5, 9)), (F(1, 3), F(2, 3)), (F(2, 3), F(5, 6))])
# X = {x0 >= 5/4 x1, x0 <= 2 x1, s0 >= s1/2, s0 <= 4/5 s1} with x_a = 1 - s_a; each vertex has exactly two active rows
rows = [lambda s0, s1: (1 - s0) - T1 * (1 - s1), lambda s0, s1: T2 * (1 - s1) - (1 - s0), lambda s0, s1: s0 - H1 * s1, lambda s0, s1: H2 * s1 - s0]
check("a. the four points satisfy the four rows, each with exactly two rows active", all(all(r(*v) >= 0 for r in rows) and sum(r(*v) == 0 for r in rows) == 2 for v in V))
# all pairwise intersections of the four boundary lines a s0 + b s1 = c: the feasible ones are exactly the four points
lines = [(F(-1), T1, T1 - 1), (F(-1), T2, T2 - 1), (F(1), -H1, F(0)), (F(1), -H2, F(0))]
inter = []
for i in range(4):
    for j in range(i + 1, 4):
        (a, b, c), (a2, b2, c2) = lines[i], lines[j]; dt = a * b2 - a2 * b
        if dt != 0: inter.append(((c * b2 - c2 * b) / dt, (a * c2 - a2 * c) / dt))
feas = [v for v in inter if all(r(*v) >= 0 for r in rows)]
check("a. the six pairwise intersections of the boundary lines are the four vertices, (1,1) and (0,0); only the four are feasible",
      len(inter) == 6 and sorted(feas) == sorted(V) and sorted(v for v in inter if v not in feas) == [(F(0), F(0)), (F(1), F(1))])
check("a. X is bounded: the rows give 0 <= s1 <= 1 and s1/2 <= s0 <= 4 s1/5 (the pairs force 1 - s1 >= 0 and s1 >= 0)", T1 < T2 and H1 < H2)
smin = min(min(v) for v in V); smax = max(max(v) for v in V)
check("a. (G1), (G2), (G4): 1/6 <= s_a <= 5/6 on X (affine, checked at the vertices), so Sigma is empty", smin == F(1, 6) and smax == F(5, 6))
kappa = F(36, 5) * 3                                 # s(1-s) >= 5/36 on [1/6, 5/6]; |d_a| <= 3 at the vertices
check("a. (G3) with kappa = 108/5: |d_a| <= 3 at the vertices and s_a(1 - s_a) >= 5/36", all(abs(d1f(*v)) <= 3 and abs(d0f(*v)) <= 3 for v in V) and F(1, 6) * F(5, 6) == F(5, 36))
# d_a = delta_a + theta_a0 (1 - s0) + theta_a1 (1 - s1)
de1, t10, t11, de0, t00, t01 = F(2), F(-3), F(-3), F(-2), F(4), F(1)
pts2 = [(F(1, 3), F(1, 2)), (F(2, 7), F(3, 5)), (F(0), F(0)), (F(1), F(0))]
check("a. d_1 = 2 - 3(1-s0) - 3(1-s1), d_0 = -2 + 4(1-s0) + (1-s1)", all(d1f(a, b) == de1 + t10 * (1 - a) + t11 * (1 - b) and d0f(a, b) == de0 + t00 * (1 - a) + t01 * (1 - b) for a, b in pts2))
tp = [F(0), F(1)]
phi1 = add([de1 + t11], scal(t10, tp)); phi0 = scal(-1, add(scal(de0, tp), add([t01], scal(t00, tp))))
chi = add(scal(-1, mul(tp, add(scal(de1, tp), add([t11], scal(t10, tp))))), add([de0 + t01], scal(t00, tp)))
pp = mul(phi1, phi0)
E = add(mul(tp, der(pp)), scal(-1, pp)); D = add(mul(tp, der(chi)), scal(-1, chi))
L = add(mul(tp, mul(E, E)), scal(-1, mul(pp, mul(D, D))))
check("a. phi_1 = -(3t+1), phi_0 = -(2t+1), chi = t^2 + 7t - 1", phi1 == [F(-1), F(-3)] and phi0 == [F(-1), F(-2)] and chi == [F(-1), F(7), F(1)])
check("a. E = 6t^2 - 1, D = t^2 + 1", E == [F(-1), F(0), F(6)] and D == [F(1), F(0), F(1)])
L_claim = [F(c) for c in (-1, -4, -8, -22, -13, 31, -6)]
check("a. L = -6t^6 + 31t^5 - 13t^4 - 22t^3 - 8t^2 - 4t - 1", L == L_claim)
grid = [(T1 + (T2 - T1) * F(i, 12), H1 + (H2 - H1) * F(j, 12)) for i in range(13) for j in range(13)]
def f_nf(t, eta): return ev(phi1, t) * eta + ev(phi0, t) / (t * eta) + ev(chi, t) / t
check("a. normal form equals the definition of f exactly at 169 rational points of X", all(f_def(*point(t, e)) == f_nf(t, e) for t, e in grid))
check("a. (t, eta) of the reconstructed points are the given ones", all((1 - point(t, e)[0]) / (1 - point(t, e)[1]) == t and point(t, e)[0] / point(t, e)[1] == e for t, e in grid))

# ---- b. reduction to one variable ----
check("b. phi_1 < 0 and phi_0 < 0 on [5/4, 2] (affine: end points)", all(ev(p, x) < 0 for p in (phi1, phi0) for x in (T1, T2)))
# eta_hat(t)^2 = (2t+1)/(t(3t+1)); 1/4 < . < 16/25 on [5/4, 2]  <=>  3t^2 - 7t - 4 < 0 and 48t^2 - 34t - 25 > 0
pA = [F(-4), F(-7), F(3)]; pB = [F(-25), F(-34), F(48)]
check("b. 3t^2 - 7t - 4 < 0 on [5/4, 2] (convex: end points)", ev(pA, T1) < 0 and ev(pA, T2) < 0)
check("b. 48t^2 - 34t - 25 > 0 on [5/4, 2] (positive at 5/4 and increasing there)", ev(pB, T1) > 0 and ev(der(pB), T1) > 0)
check("b. these two inequalities are 1/4 < (2t+1)/(t(3t+1)) < 16/25", add(scal(4, [F(1), F(2)]), scal(-1, [F(0), F(1), F(3)])) == scal(-1, pA)
      and add(scal(16, [F(0), F(1), F(3)]), scal(-25, [F(1), F(2)])) == pB)

# ---- c. the one-variable problem ----
check("c. E > 0 and D > 0 on [5/4, 2]", ev(E, T1) > 0 and ev(der(E), T1) > 0 and all(c >= 0 for c in D))
check("c. D^2 phi_1 phi_0 - t E^2 = -L (so sign h' = sign(-L) where D, E > 0)", add(mul(mul(D, D), pp), scal(-1, mul(tp, mul(E, E)))) == scal(-1, L))
check("c. L(5/4) < 0 < L(2)", ev(L, T1) < 0 < ev(L, T2))
print(f"     L(5/4) = {ev(L, T1)},  L(2) = {ev(L, T2)}")
def divmod_poly(p, q):
    p = list(p); out = [Fr(0)] * max(1, len(p) - len(q) + 1)
    while len(p) >= len(q) and any(p):
        c = p[-1] / q[-1]; k = len(p) - len(q); out[k] = c
        for i, b in enumerate(q): p[i + k] -= c * b
        p = trim(p)
        if p == [0]: break
        if len(p) < len(q): break
    return trim(out), trim(p)
def sturm(p):
    seq = [p, der(p)]
    while seq[-1] != [0]:
        _, r = divmod_poly(seq[-2], seq[-1]); seq.append(scal(-1, r))
    return seq[:-1]
def changes(seq, x):
    v = [ev(q, x) for q in seq]; v = [a for a in v if a != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))
st = sturm(L)
check("c. L has exactly one root in (5/4, 2) (Sturm)", changes(st, T1) - changes(st, T2) == 1)
print(f"     real roots of L in (0, 100): {changes(st, F(0)) - changes(st, F(100))}")
lo, hi = T1, T2
for _ in range(200):
    mid = (lo + hi) / 2
    if ev(L, mid) < 0: lo = mid
    else: hi = mid
def Mval(t): return ev(chi, t) / t - 2 * ev(E, t) / ev(D, t)
tstar = float(lo); eta_star = sqrt(float(ev(phi0, lo) / (lo * ev(phi1, lo)))); Mlo, Mhi = sorted((Mval(lo), Mval(hi)))
Mstar = float(Mval(lo))
print(f"     t* ~ {tstar:.12f},  eta* ~ {eta_star:.12f},  M ~ {Mstar:.12f},  (s0*, s1*) ~ ({eta_star * (tstar - 1) / (tstar - eta_star):.6f}, {(tstar - 1) / (tstar - eta_star):.6f})")
check("c. t* in (5/4, 2) and eta* in (1/2, 4/5)", 1.25 < tstar < 2 and 0.5 < eta_star < 0.8)
def h(t): return float(ev(chi, t) / t) - 2 * sqrt(float(ev(pp, t) / t))
check("c. h(t*) equals chi/t - 2E/D at t* (to 1e-12), and exceeds h(5/4) and h(2)", abs(h(lo) - Mstar) < 1e-12 and Mstar > h(T1) and Mstar > h(T2))
print(f"     h(5/4) = {h(T1):.9f},  h(2) = {h(T2):.9f}")

# ---- d. minimal polynomial of M: Res_t(L, z t D - (chi D - 2 t E)) by evaluation and interpolation ----
def det(M):
    M = [row[:] for row in M]; n = len(M); d = Fr(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None: return Fr(0)
        if piv != i: M[i], M[piv] = M[piv], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            c = M[r][i] / M[i][i]
            if c: M[r] = [a - c * b for a, b in zip(M[r], M[i])]
    return d
def sylvester(p, q):                       # ascending coefficient lists -> matrix (descending rows)
    m, n = len(p) - 1, len(q) - 1; P = p[::-1]; Q = q[::-1]; N = m + n
    rows = [[Fr(0)] * i + P + [Fr(0)] * (N - m - 1 - i) for i in range(n)]
    rows += [[Fr(0)] * i + Q + [Fr(0)] * (N - n - 1 - i) for i in range(m)]
    return rows

G0 = scal(-1, add(mul(chi, D), scal(-2, mul(tp, E)))); G1 = mul(tp, D)            # G = G0 + z G1, degree 4 in t
check("d. deg_t of z t D - (chi D - 2 t E) is 4 with constant leading coefficient -1", len(G0) == 5 and len(G1) == 4 and G0[-1] == -1)
def res_at(zv): return det(sylvester(L, add(G0, scal(zv, G1))))
def interpolate(xs, ys):
    poly = [Fr(0)]
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        term = [yi]
        for j, xj in enumerate(xs):
            if j != i: term = scal(F(1) / (xi - xj), mul(term, [-xj, F(1)]))
        poly = add(poly, term)
    return poly
pts = [F(k) for k in range(-3, 4)]
Rz = interpolate(pts, [res_at(zv) for zv in pts])
check("d. the interpolated resultant reproduces two further evaluations (degree <= 6 in z)", ev(Rz, F(5)) == res_at(F(5)) and ev(Rz, F(-7, 3)) == res_at(F(-7, 3)))
den = reduce(lambda a, b: a * b // gcd(a, b), [c.denominator for c in Rz], 1)
ints = [int(c * den) for c in Rz]; g = reduce(gcd, [abs(c) for c in ints]); ints = [c // g for c in ints]
if ints[-1] < 0: ints = [-c for c in ints]
print("     primitive part of the resultant, ascending:", ints)
R_claim = [-892, -6396, 70787, -26773, 3846, -247, 6]
check("d. primitive resultant equals the stated R(z), degree 6", ints == R_claim and len(ints) == 7)
Rq = [F(c) for c in ints]
check("d. R changes sign across the enclosure of M of width < 1e-50 (M is a root of R)", Mhi - Mlo < F(1, 10**50) and ev(Rq, Mlo) * ev(Rq, Mhi) < 0)
IL, IH = F(1739, 10000), F(1740, 10000)
stR = sturm(Rq)
check("d. R has exactly one real root in (1739/10000, 1740/10000) (Sturm), and the enclosure of M lies in it",
      ev(Rq, IL) != 0 and ev(Rq, IH) != 0 and changes(stR, IL) - changes(stR, IH) == 1 and IL < Mlo and Mhi < IH)
# ---- irreducibility over F_p ----
def irreducible_mod_p(coefs, p):
    f = [c % p for c in coefs]
    while f and f[-1] == 0: f.pop()
    n = len(f) - 1
    inv = pow(f[-1], p - 2, p); f = [(c * inv) % p for c in f]
    def pmod(a):
        a = a[:]
        while len(a) > n:
            c = a[-1]
            if c:
                for i in range(n + 1): a[len(a) - 1 - n + i] = (a[len(a) - 1 - n + i] - c * f[i]) % p
            a.pop()
        return a + [0] * (n - len(a))
    def pmul(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % p
        return pmod(r)
    def ppow(a, e):
        r = [1] + [0] * (n - 1)
        while e:
            if e & 1: r = pmul(r, a)
            a = pmul(a, a); e >>= 1
        return r
    def pgcd(a, b):
        a = a[:]; b = b[:]
        strip = lambda v: (v.pop() if v and v[-1] == 0 else None)
        while a and a[-1] == 0: a.pop()
        while b and b[-1] == 0: b.pop()
        while b:
            while len(a) >= len(b) and a:
                c = (a[-1] * pow(b[-1], p - 2, p)) % p; k = len(a) - len(b)
                for i, y in enumerate(b): a[i + k] = (a[i + k] - c * y) % p
                while a and a[-1] == 0: a.pop()
            a, b = b, a
        return len(a) - 1                                # degree of the gcd
    x = [0, 1] + [0] * (n - 2)
    frob = x; powers = {}
    for k in range(1, n + 1):
        frob = ppow(frob, p); powers[k] = frob            # x^(p^k) mod f
    sub = lambda a: [(u - v) % p for u, v in zip(a, x)]
    full = all(c == 0 for c in sub(powers[n]))            # x^(p^n) = x
    coprime = all(pgcd(f[:], sub(powers[n // q])) == 0 for q in (2, 3) if n % q == 0)
    return n, full, coprime
P0 = 13
first = None
for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
    if R_claim[-1] % p == 0: continue
    n, full, coprime = irreducible_mod_p(R_claim, p)
    if p == P0: check(f"d. R mod {p} has degree 6, z^({p}^6) = z, gcd with z^({p}^2) - z and z^({p}^3) - z trivial", n == 6 and full and coprime)
    elif n == 6 and full and coprime: print(f"     (information) R mod {p} is irreducible")
    if first is None and n == 6 and full and coprime: first = p
print(f"     smallest prime with irreducible reduction: {first}")
f13 = [c % P0 for c in R_claim]; inv = pow(f13[-1], P0 - 2, P0)
print(f"     monic reduction modulo {P0}, ascending:", [((c * inv) % P0) for c in f13])

# ---- e. grid search with f from its definition ----
best = max(float(f_def(*point(T1 + (T2 - T1) * F(i, 300), H1 + (H2 - H1) * F(j, 300)))) for i in range(301) for j in range(301))
check("e. grid maximum of f (definition) on X is below M and within 1e-4 of it", best <= Mstar + 1e-15 and Mstar - best < 1e-4)
print(f"     grid maximum {best:.9f},  M {Mstar:.9f}; values at the vertices: {[round(float(f_def(*v)), 6) for v in V]}")

# ---- f. causal realisation: p_a = mu_a = 1/2, d_1 = p_0 D_1, d_0 = p_1 D_0 scaled by 1/100 ----
okc = True; mincell = F(1)
for (a0, a1) in V:
    for s, d in ((a0, d0f(a0, a1) / 100), (a1, d1f(a0, a1) / 100)):
        Dcov = 2 * d                                  # Cov(Y, U | A = a)
        cells = [s / 2 + Dcov, s / 2 - Dcov, F(1, 2) - s / 2 - Dcov, F(1, 2) - s / 2 + Dcov]   # P(Y=1,U=1|a), P(Y=0,U=1|a), P(Y=1,U=0|a), P(Y=0,U=0|a)
        okc = okc and all(c > 0 for c in cells) and sum(cells) == 1; mincell = min(mincell, min(cells))
    pa1u1 = a1 / (a0 + a1); pa1u0 = (1 - a1) / (2 - a0 - a1)
    okc = okc and F(1, 20) < pa1u1 < F(19, 20) and F(1, 20) < pa1u0 < F(19, 20)
check("f. causal realisation: positive cells and strict e-positivity (e = 1/20) at the four vertices", okc)
print(f"     smallest conditional cell probability over the vertices: {mincell}")
check("f. P(A=1|U=1) = 1/(1+eta) in [5/9, 2/3] and P(A=1|U=0) = 1/(1+t) in [1/3, 4/9] on X", 1 / (1 + H2) == F(5, 9) and 1 / (1 + H1) == F(2, 3) and 1 / (1 + T2) == F(1, 3) and 1 / (1 + T1) == F(4, 9))

# ---- optional cross-check with SymPy ----
try:
    import sympy as sp
    t, z, s0, s1 = sp.symbols("t z s0 s1")
    fs = (s0 - s1) * ((3 * s0 + 3 * s1 - 4) / (s1 * (1 - s1)) + (3 - 4 * s0 - s1) / (s0 * (1 - s0)))
    eta = sp.symbols("eta", positive=True)
    sub = {s1: (t - 1) / (t - eta), s0: eta * (t - 1) / (t - eta)}
    nf = -(3 * t + 1) * eta - (2 * t + 1) / (t * eta) + (t**2 + 7 * t - 1) / t
    check("SymPy: normal form identity (symbolic)", sp.simplify(fs.subs(sub) - nf) == 0)
    Ls = sum(int(c) * t**i for i, c in enumerate(L_claim))
    check("SymPy: L is irreducible over Q", sp.Poly(Ls, t).is_irreducible)
    Ms = (t**2 + 7 * t - 1) / t - 2 * (6 * t**2 - 1) / (t**2 + 1)
    Rs = sp.Poly(sp.resultant(Ls, sp.numer(sp.together(z - Ms)), t), z).primitive()[1]
    if Rs.LC() < 0: Rs = -Rs
    check("SymPy: primitive resultant equals R(z)", [int(c) for c in Rs.all_coeffs()[::-1]] == R_claim)
    check("SymPy: R(z) is irreducible over Q", Rs.is_irreducible)
    # stationarity and second-order condition of f in (s0, s1) at the reconstructed point, 40 digits
    tv = sp.nsolve(Ls, t, 1.49, prec=50); ev_ = sp.sqrt((2 * tv + 1) / (tv * (3 * tv + 1)))
    pt = {s1: (tv - 1) / (tv - ev_), s0: ev_ * (tv - 1) / (tv - ev_)}
    grad = [sp.N(sp.diff(fs, v).subs(pt), 40) for v in (s0, s1)]
    Hm = sp.Matrix(2, 2, lambda i, j: sp.N(sp.diff(fs, (s0, s1)[i], (s0, s1)[j]).subs(pt), 30))
    check("SymPy: gradient of f in (s0, s1) vanishes at the point (to 1e-35)", all(abs(g_) < sp.Float(10) ** -35 for g_ in grad))
    check("SymPy: Hessian of f is negative definite at the point", Hm[0, 0] < 0 and Hm.det() > 0)
    print(f"     SymPy: Hessian {[[float(Hm[i, j]) for j in range(2)] for i in range(2)]}")
except ImportError:
    print("     (SymPy not installed: cross-check skipped)")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
raise SystemExit(0 if ok else 1)
