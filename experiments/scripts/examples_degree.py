"""examples_degree.py -- exact algebraic degree of the optimal values of the application examples.

Reads experiments/results/examples/examples_poly.json (written by examples.R): for each example and endpoint whose optimum
is a face candidate, a polynomial R(z) with rational coefficients (low to high) having the optimal value among its
roots, and a rational enclosure [lo, hi] of the value of width <= 2^-256. Factors R over Q (SymPy) and keeps the
irreducible factor that changes sign across the enclosure and has exactly one root in it (Sturm count); its degree is
the algebraic degree of the optimal value. Writes experiments/results/examples/examples_degree.json.
"""
import json
from fractions import Fraction
import sympy as sp

z = sp.symbols("z")
P = json.load(open("experiments/results/examples/examples_poly.json"))
out = {}
for ex, ends in P.items():
    for end, d in (ends or {}).items():
        key = f"{ex}:{end}"
        if not d.get("coef"):
            out[key] = dict(type=d["type"], degree=None, note="no polynomial (square-root branch or rational value)")
            continue
        co = [sp.Rational(c) for c in (d["coef"] if isinstance(d["coef"], list) else [d["coef"]])]
        R = sp.Poly(sum(c * z**k for k, c in enumerate(co)), z, domain="QQ")
        lo, hi = (sp.Rational(x) for x in d["enc"])
        hits = []
        for fac, mult in sp.factor_list(R)[1]:
            f = sp.Poly(fac, z)
            n = f.count_roots(lo, hi)
            if n >= 1:
                hits.append(dict(degree=int(f.degree()), roots_in_enclosure=int(n), irreducible=bool(f.is_irreducible),
                                 poly=str(f.as_expr())))
        out[key] = dict(type=d["type"], degree_R=int(R.degree()), factors_with_root=hits,
                        degree=hits[0]["degree"] if len(hits) == 1 and hits[0]["roots_in_enclosure"] == 1 else None)
        print(key, d["type"], "deg R", R.degree(), [(h["degree"], h["roots_in_enclosure"], h["irreducible"]) for h in hits])
json.dump(out, open("experiments/results/examples/examples_degree.json", "w"), indent=1)
