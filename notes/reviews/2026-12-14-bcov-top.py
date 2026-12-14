"""Bordered determinant test by Cauchy–Binet and direct derivatives."""

import json
from fractions import Fraction
from itertools import combinations
from math import factorial
from pathlib import Path

from flint import fmpz_mat

folder = (
    Path(__file__).resolve().parents[2] / "explore/iib-bcov/operator/fusion-general"
)
doc = json.loads((folder / "top.json").read_bytes())
a = doc["polarization"]
p, v, q = a["p"], a["v"], a["q"]


def dp(z, x):
    return sum(i * j for i, j in zip(z, x, strict=True))


assert all(dp(x, y) == 0 for x, y in zip(p, v))
assert not any(map(sum, zip(*p))) and not any(map(sum, zip(*v)))


def omitted(labels, insert):
    Y = [x for i, x in enumerate(p) if i not in labels]
    T = [x for i, x in enumerate(insert) if i not in labels]
    val, deriv = 0, 0
    for J in combinations(seeds, 5 - len(Y)):
        F = Y + list(J)
        det = int(fmpz_mat(F).det())
        val += det**2
        deriv += (
            2
            * det
            * sum(
                int(fmpz_mat(F[:i] + [row] + F[i + 1 :]).det())
                for i, row in enumerate(T)
            )
        )
    return val, deriv


total = [0] * 3
for mask in range(1, 128):
    seeds = [x for i, x in enumerate(q) if mask >> i & 1]
    insert = [[sum(dp(x, w) * x[j] for x in seeds) for j in range(5)] for w in v]
    h, d = omitted([1], insert)
    assert all(omitted([i], insert) == (h, d) for i in range(5))
    table = {ij: omitted(ij, insert) for ij in combinations(range(5), 2)}
    for ij, (b, e) in table.items():
        for kl, (c, f) in table.items():
            if kl < ij:
                continue
            k = 2 - len(set(ij).intersection(kl))
            total[k] += (-1) ** (7 - len(seeds)) * (
                2 * h * d * b * c + h * h * (b * f + c * e)
            )
result = [str(Fraction(t, factorial(7))) for t in total]
assert result == a["coefficients"]
print(json.dumps(result, indent=1))
