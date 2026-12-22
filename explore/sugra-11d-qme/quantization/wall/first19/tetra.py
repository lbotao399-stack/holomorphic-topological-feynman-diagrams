"""Highest Hessian coefficients in all five three-row spectator types."""

import os
import sys
from fractions import Fraction
from itertools import product
from math import factorial, lcm
from pathlib import Path

root = Path(
    os.environ.get("WALL_ROOT", Path(__file__).resolve().parent.parent)
).resolve()
sys.path.insert(0, str(root / "minimal"))
import project as m


def coeffs(weight):
    # Solve both raising equations over the rationals.
    M = []
    for t in product(range(3), repeat=6):
        i, j, k, a, b, c = t
        if i + j + k == 2 and (11 - i - a - b, 5 - j + a - c, 2 - k + b + c) == weight:
            M.append(t)
    piv = {}
    for t in M:
        v = {}
        for r in (1, 2):
            for u, z in m.raising(*t, r):
                v[r, u] = v.get((r, u), 0) + Fraction(z)
        v["scale", t] = Fraction(1)
        while any(i != "scale" and z for (i, u), z in v.items()):
            w = min((i, u) for (i, u), z in v.items() if i != "scale" and z)
            if w not in piv:
                piv[w] = {k: z / v[w] for k, z in v.items()}
                break
            c = v[w]
            for k, z in piv[w].items():
                v[k] = v.get(k, 0) - z * c
        else:
            cols = {
                u: z * factorial(u[3]) * factorial(u[4]) * factorial(u[5])
                for (i, u), z in v.items()
                if i == "scale" and z
            }
            factor = lcm(*(z.denominator for z in cols.values()))
            yield {u: int(z * factor) for u, z in cols.items()}


if __name__ == "__main__":
    assert __debug__
    for wt, expected in [
        ((11, 4, 1), 891),
        ((11, 3, 2), 113),
        ((10, 5, 1), 353),
        ((10, 4, 2), 584),
        ((9, 5, 2), 240),
    ]:
        (v,) = coeffs(wt)
        m.table = v
        m.allow = {u for w in v for u in product(*(range(e + 1) for e in w))}
        t = m.expand()
        z = m.check(t, m.reflection(0))
        assert z == expected
        print("Hessian", wt, len(t), "monomials", z)
