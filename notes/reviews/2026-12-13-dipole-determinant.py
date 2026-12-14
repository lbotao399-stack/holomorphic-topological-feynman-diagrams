"""Inversion of simultaneous moments and reverse-cycle checks."""

from functools import cache
from fractions import Fraction as F
from itertools import product
from math import factorial, prod, comb
from flint import fmpq as Q, fmpq_mat as Matrix
import json
import verify_20261213_bulk3_angular as z


@cache
def rise(t, n):
    return prod(range(t, t + n))


@cache
def cross(i, j):
    return (
        F(rise(5, i), rise(7, i))
        * prod(F(rise(t, i), rise(t + 3, i)) for t in range(1, 4))
        * prod(F(rise(t, j), rise(t + 2, j)) for t in range(2, 6))
        * F(rise(4, i) * rise(1, j), rise(8, i + j))
    )


def direct(m, k, i, j, d=0):
    p = 8 + i + j + d
    u = 3 + i + d
    v = 3 + j + d
    return sum(
        F((-1) ** h * comb(m, h) * comb(k, h) * factorial(h), rise(p + h - 1, h))
        * F(
            rise(u + h, m - h) * rise(v + h, k - h),
            rise(p + 2 * h, m - h) * rise(p + 2 * h, k - h),
        )
        * marked(i + h, j + h, d)
        for h in range(min(m, k) + 1)
    )


@cache
def marked(i, j, d):
    return (
        sum(
            (-1) ** r * comb(d, r) * direct(d - r, d - r, i + r, j + r)
            for r in range(d + 1)
        )
        if d
        else cross(i, j)
    )


def chart(idx):
    edges = z.DATA[idx]["edges"]
    inc = z.incidence(edges, list(range(12)))
    tree = []
    for j in range(16):
        if Matrix([inc[k] for k in tree + [j]]).rank() > len(tree):
            tree.append(j)
    sign = -Matrix([inc[k] for k in tree]).det() * (-1) ** sum(
        s - j for j, s in enumerate(tree)
    )
    solve = z.original(idx)
    values = []
    c, g = Q(3, 2), Q(4, 7)
    for bump in (3, 7):
        lengths = [Q(j + bump, j * j + 13) for j in range(16)]
        density, Y = solve(lengths)
        lengths[14] /= c
        lengths[15] /= g
        new, Z = solve(lengths)
        a, b = Y[14, 0] - Y[14, 1], Y[15, 2]
        l, r = Y[14, 2], Y[15, 0] - Y[15, 1]
        delta = (1 + (c - 1) * a) * (1 + (g - 1) * b) - (c - 1) * (g - 1) * l * r
        z.check(density * (c * g) ** 3 == new * delta**8, "Jacobian")
        for j in range(16):
            scale = c if j == 14 else g if j == 15 else Q(1)
            z.check(
                (Z[j, 0] - Z[j, 1]) * delta
                == scale
                * ((Y[j, 0] - Y[j, 1]) * (1 + (g - 1) * b) - Y[j, 2] * (g - 1) * r),
                "First dipole",
            )
            z.check(
                Z[j, 2] * delta
                == scale
                * (Y[j, 2] * (1 + (c - 1) * a) - (Y[j, 0] - Y[j, 1]) * (c - 1) * l),
                "Second dipole",
            )
        values.append(list(map(str, [density * sign, new * sign, delta])))
    return dict(index=idx, edges=[14, 15], values=values)


def checks():
    import sys

    sys.path[:0] = [str(z.BULK), str(z.ROOT / "code")]
    import simultaneous

    data = json.loads((z.BULK / "simultaneous.json").read_bytes())
    indices = [
        idx
        for idx, rec in enumerate(z.DATA)
        if [8, 9] in rec["edges"] and [10, 11] in rec["edges"]
    ]
    obs = [chart(j) for j in indices]
    z.check(len(indices) == 22 and obs == data["charts"], "All charts")
    answer = data["series"]
    mass = -prod(F(factorial(t - 1), factorial(t + 1)) for t in [2, 3, 4, 5, 5])
    mass *= prod(F(2 * factorial(t - 1), factorial(t + 2)) for t in [1, 2, 3])
    mass *= F(12, factorial(7))
    z.check(str(mass) == answer["bare"], "Beta integrals")
    for args, v in answer["samples"]:
        z.check(str(direct(*args)) == v, args)
    cases = []
    for row in answer["checks"]:
        i, j, d = row["extra"]
        z.check(str(marked(i, j, d)) == row["constant"], row)
        for m, k in product(range(7), repeat=2):
            val = sum(
                (-1) ** r
                * comb(d, r)
                * simultaneous.moment(m + d - r, k + d - r, i + r, j + r)
                for r in range(d + 1)
            )
            z.check(val == direct(m, k, i, j, d), (m, k, i, j, d))
            cases.append([m, k, i, j, d, str(val)])
    z.check(len(cases) == 343, "All determinant tests")
    records = []
    for m, k, i, j in product(range(13), repeat=4):
        if m + k + i + j > 12:
            continue
        val = direct(m, k, i, j)
        z.check(val == simultaneous.moment(m, k, i, j), (m, k, i, j))
        records.append([m, k, i, j, str(val)])
    z.check(len(records) == comb(16, 4), "Total degree")
    return dict(
        graphs=indices,
        volume=str(mass),
        all_charts=z.digest(obs),
        determinants=len(cases),
        determinant_digest=z.digest(cases),
        degree12=len(records),
        degree12_digest=z.digest(records),
        examples=[
            [args, str(direct(*args))]
            for args in [(12, 4, 5, 7), (30, 25, 4, 8), (100, 100, 0, 0)]
        ],
    )


if __name__ == "__main__":
    print(json.dumps(checks(), sort_keys=True, indent=1))
