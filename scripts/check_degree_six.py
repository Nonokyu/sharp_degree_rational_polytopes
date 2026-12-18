"""check_degree_six.py

Exact verification that the bound six on the algebraic degree of the optimal value is
attained (Corollary 1(b) of the paper). This script re-derives every object
independently, in two ways:
  (1) pure Python: exact rational polynomial arithmetic (fractions.Fraction), a resultant computed as the
      determinant of the Sylvester matrix over Q[z] by evaluation and interpolation, and an irreducibility test over
      the prime field F_p (distinct-degree criterion);
  (2) SymPy, if it is installed: the same resultant and a factorisation over Q.

Instance: X = [0, 1],  s_0(u) = (5 - 4u)/10,  s_1(u) = (8 - 5u)/10,  d_0 = d_1 = 1.
  f = (s_0 - s_1) { d_1 / (s_1 (1 - s_1)) + d_0 / (s_0 (1 - s_0)) } = A(u) / B(u).
Claims checked:
  a. A, B and H (numerator of f', f' = 10 H / B^2) are the stated polynomials; (G1)-(G4) hold with kappa = 12;
  b. H(0) > 0 > H(1), so the maximum over [0, 1] is at an interior root of H; that root is unique in (0, 1);
  c. R(z) = primitive part of Res_u(H, A - z B) has degree 6 and is irreducible over Q;
  d. the causal realisation with d_a = 1/100 (binary outcome, p_a = mu_a = 1/2, D_a = 1/50) has nonnegative cells
     and satisfies e-positivity with e = 1/20 on the whole segment.
Run from the project root: python3 -I scripts/check_degree_six.py   (prints the checks; exits non-zero on failure)
"""
from fractions import Fraction as Fr
from math import gcd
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
s0 = [F(5, 10), F(-4, 10)]; s1 = [F(8, 10), F(-5, 10)]
x0 = add([F(1)], scal(-1, s0)); x1 = add([F(1)], scal(-1, s1))
d0 = [F(1)]; d1 = [F(1)]
Num = mul(add(s0, scal(-1, s1)), add(mul(mul(d1, s0), x0), mul(mul(d0, s1), x1)))
Den = mul(mul(s0, x0), mul(s1, x1))
# clear denominators: f = A / B with integer coefficients
A = scal(F(10000), Num); B = scal(F(10000), Den)
A_claim = [F(c) for c in (-1230, -490, 1530, -410)]
B_claim = [F(c) for c in (400, 750, -881, -480, 400)]
ok = True
def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name); ok = ok and bool(cond)
check("a. A(u) = -410u^3 + 1530u^2 - 490u - 1230", A == A_claim)
check("a. B(u) = 400u^4 - 480u^3 - 881u^2 + 750u + 400", B == B_claim)
Hfull = add(mul(der(A), B), scal(-1, mul(A, der(B))))        # numerator of f'
H = scal(F(1, 10), Hfull)
H_claim = [F(c) for c in (72650, -94326, -154739, 88260, 168361, -122400, 16400)]
check("a. H(u) = (A'B - AB')/10 equals the stated sextic", H == H_claim)
# (G1)-(G4): s_a in (0,1) on [0,1] (affine, check the ends); (G3) with kappa = 12 (s(1-s) is concave: check the ends)
ends = [F(0), F(1)]
check("a. (G1),(G2),(G4): 0 < s_a < 1 at both ends", all(0 < ev(s, u) < 1 for s in (s0, s1) for u in ends))
check("a. (G3) with kappa = 12: 1 <= 12 s_a (1 - s_a) at both ends",
      all(1 <= 12 * ev(s, u) * (1 - ev(s, u)) for s in (s0, s1) for u in ends))
check("b. H(0) = 72650 > 0 and H(1) = -25794 < 0", ev(H, F(0)) == 72650 and ev(H, F(1)) == -25794)

# number of real roots of H in (0, 1) by a Sturm sequence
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
st = sturm(H)
nroots = changes(st, F(0)) - changes(st, F(1))
check("b. H has exactly one root in (0, 1) (Sturm)", nroots == 1)
# locate it and the value
lo, hi = F(0), F(1)
for _ in range(60):
    mid = (lo + hi) / 2
    if ev(H, mid) > 0: lo = mid
    else: hi = mid
ustar = float((lo + hi) / 2); zstar = float(ev(A, (lo + hi) / 2) / ev(B, (lo + hi) / 2))
print(f"     u* ~ {ustar:.6f},  f(u*) ~ {zstar:.6f},  f(0) = {float(ev(A, F(0)) / ev(B, F(0))):.6f},  f(1) = {float(ev(A, F(1)) / ev(B, F(1))):.6f}")
check("b. f(u*) exceeds both end values", zstar > float(ev(A, F(0)) / ev(B, F(0))) and zstar > float(ev(A, F(1)) / ev(B, F(1))))

# ---- resultant Res_u(H, A - z B) as a polynomial in z: evaluate at integers and interpolate ----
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
def res_at(z):
    G = add(A, scal(-z, B)); G = G + [Fr(0)] * (5 - len(G))      # keep formal degree 4 in u
    return det(sylvester(H, G))
pts = [F(k) for k in range(-3, 4)]         # 7 points determine a polynomial of degree <= 6
vals = [res_at(z) for z in pts]
def interpolate(xs, ys):
    poly = [Fr(0)]
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        term = [yi]
        for j, xj in enumerate(xs):
            if j != i: term = scal(F(1) / (xi - xj), mul(term, [-xj, F(1)]))
        poly = add(poly, term)
    return poly
Rz = interpolate(pts, vals)
check("c. the interpolated resultant reproduces an eighth evaluation (degree <= 6 in z)", ev(Rz, F(5)) == res_at(F(5)))
den = reduce(lambda a, b: a * b // gcd(a, b), [c.denominator for c in Rz], 1)
ints = [int(c * den) for c in Rz]; g = reduce(gcd, [abs(c) for c in ints]); ints = [c // g for c in ints]
if ints[-1] < 0: ints = [-c for c in ints]
R_claim = [25631888000, 286578475200, 273588032945, 213316334136, 101459396349, 31536695520, 7076322000]
print("     primitive part of the resultant, ascending:", ints)
check("c. primitive resultant equals the stated R(z), degree 6", ints == R_claim)
# isolating interval of the maximum M = f(u*), a root of R: M >= f(lo) > -21974/10000 because u* in [lo, hi] maximizes f;
# M < -21972/10000 because B > 0 and A + (21972/10000) B < 0 on [0, 1] (Sturm), i.e. f < -21972/10000 on [0, 1]
IL, IH = F(-21974, 10000), F(-21972, 10000)
Rq = [F(c) for c in ints]; stR = sturm(Rq)
Pq = [a_ + IH * -1 * b_ for a_, b_ in zip(A + [F(0)] * (len(B) - len(A)), B)]   # A - IH B = A + (21972/10000) B
stB = sturm(B); stP = sturm(Pq)
fl = ev(A, lo) / ev(B, lo)
check("c. R has exactly one real root in (-21974/10000, -21972/10000) (Sturm), and M lies in it",
      ev(Rq, IL) != 0 and ev(Rq, IH) != 0 and changes(stR, IL) - changes(stR, IH) == 1 and fl > IL
      and ev(B, F(0)) > 0 and changes(stB, F(0)) - changes(stB, F(1)) == 0
      and ev(Pq, F(0)) < 0 and changes(stP, F(0)) - changes(stP, F(1)) == 0)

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
for p in (13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
    if R_claim[-1] % p == 0: continue
    n, full, coprime = irreducible_mod_p(R_claim, p)
    if p == 13: check("c. R mod 13 has degree 6, z^(13^6) = z, gcd with z^(13^2) - z and z^(13^3) - z trivial", n == 6 and full and coprime)
    else: print(f"     (information) R mod {p}: degree {n}, irreducible: {full and coprime}")

# ---- causal realisation ----
okc = True
for k in range(0, 101):
    u = F(k, 100); a0 = ev(s0, u); a1 = ev(s1, u)
    for s in (a0, a1):
        cells = [s / 2 + F(1, 50), s / 2 - F(1, 50), F(1, 2) - s / 2 - F(1, 50), F(1, 2) - s / 2 + F(1, 50)]
        okc = okc and all(c >= 0 for c in cells) and sum(cells) == 1
    pa1u1 = a1 / (a0 + a1); pa1u0 = (1 - a1) / (2 - a0 - a1)
    okc = okc and F(1, 20) <= pa1u1 <= F(19, 20) and F(1, 20) <= pa1u0 <= F(19, 20)
check("d. causal realisation: nonnegative cells and e-positivity (e = 1/20) on a grid of the segment", okc)

# ---- optional cross-check with SymPy ----
try:
    import sympy as sp
    u, z = sp.symbols("u z")
    As = sum(int(c) * u**i for i, c in enumerate(A_claim)); Bs = sum(int(c) * u**i for i, c in enumerate(B_claim))
    Hs = sum(int(c) * u**i for i, c in enumerate(H_claim))
    Rs = sp.Poly(sp.resultant(Hs, As - z * Bs, u), z).primitive()[1]
    if Rs.LC() < 0: Rs = -Rs
    check("SymPy: primitive resultant equals R(z)", [int(c) for c in Rs.all_coeffs()[::-1]] == R_claim)
    check("SymPy: R(z) is irreducible over Q", Rs.is_irreducible)
except ImportError:
    print("     (SymPy not installed: cross-check skipped)")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
raise SystemExit(0 if ok else 1)
