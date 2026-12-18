"""check_critical_count.py

Number of complex critical points of f on a two-dimensional face with generic rational data, for the comparison
of the degree bound six with Bezout bounds (Section 3.3 of the paper). Not a proof: a count on random instances.

On a face on which (s0, s1) = (x, y) are coordinates, d_a = alpha_a + beta_a x + gamma_a y with random rationals,
f = (x - y) {d_1 / B + d_0 / A}, A = x (1 - x), B = y (1 - y). The partial derivatives have numerators
  h_x = A^2 N_{1,x} + B (A N_{0,x} - A_x N_0),  h_y = B^2 N_{0,y} + A (B N_{1,y} - B_y N_1),  N_a = (x - y) d_a,
of degree at most five. The critical points off the lines A B = 0 are the solutions of h_x = h_y = 0, z A B = 1;
their number is read from a lex Groebner basis (shape position checked) and the solutions are computed numerically
to count those on the diagonal x = y.

Run from the project root with an interpreter that has SymPy:
  python -I scripts/check_critical_count.py [n_instances]     (default 20; seeds 1, ..., n)
"""
import random
import sys

import sympy as sp

x, y, z = sp.symbols('x y z')


def one(seed):
    random.seed(seed)

    def r():
        return sp.Rational(random.randint(-9, 9), random.randint(1, 9))

    d0 = r() + r() * x + r() * y
    d1 = r() + r() * x + r() * y
    A = x * (1 - x)
    B = y * (1 - y)
    N1 = (x - y) * d1
    N0 = (x - y) * d0
    hx = sp.expand(A**2 * sp.diff(N1, x) + B * (A * sp.diff(N0, x) - sp.diff(A, x) * N0))
    hy = sp.expand(B**2 * sp.diff(N0, y) + A * (B * sp.diff(N1, y) - sp.diff(B, y) * N1))
    # check that h_x, h_y are the numerators of the partial derivatives of f with denominator A^2 B, A B^2
    f = (x - y) * (d1 / B + d0 / A)
    assert sp.simplify(sp.diff(f, x) - hx / (A**2 * B)) == 0
    assert sp.simplify(sp.diff(f, y) - hy / (A * B**2)) == 0
    degs = (sp.Poly(hx, x, y).total_degree(), sp.Poly(hy, x, y).total_degree())
    G = sp.groebner([hx, hy, z * A * B - 1], z, x, y, order='lex')
    uni = [g for g in G.exprs if g.free_symbols <= {y}]
    lin_x = [g for g in G.exprs if z not in g.free_symbols and x in g.free_symbols
             and sp.Poly(g, x).degree() == 1]
    if len(uni) != 1 or not lin_x:
        return dict(seed=seed, degs=degs, shape=False)
    py = sp.Poly(uni[0], y)
    sq = sp.Poly(sp.quo(py, sp.gcd(py, py.diff(y))), y)
    n = sq.degree()
    # x as a function of y from the linear generator
    g = sp.Poly(lin_x[0], x)
    a1, a0 = g.all_coeffs()
    ndiag = 0
    for yv in sq.nroots(n=40, maxsteps=400):
        xv = -sp.N(a0.subs(y, yv), 40) / sp.N(a1.subs(y, yv), 40)
        if abs(complex(xv - yv)) < 1e-20:
            ndiag += 1
    return dict(seed=seed, degs=degs, shape=True, n=n, squarefree=(sq.degree() == py.degree()), diag=ndiag)


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    print("SymPy", sp.__version__)
    res = [one(s) for s in range(1, n + 1)]
    for r_ in res:
        print(r_)
    ok = [r_ for r_ in res if r_.get('shape')]
    print("instances:", n, " in shape position:", len(ok))
    print("degrees of h_x, h_y:", sorted(set(r_['degs'] for r_ in res)))
    print("number of critical points off A B = 0:", sorted(set(r_['n'] for r_ in ok)),
          " on the diagonal:", sorted(set(r_['diag'] for r_ in ok)),
          " all simple:", all(r_['squarefree'] for r_ in ok))


if __name__ == '__main__':
    main()
