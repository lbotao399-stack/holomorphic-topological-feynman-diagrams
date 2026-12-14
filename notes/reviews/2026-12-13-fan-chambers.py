"""Endpoint interpolation tests using the original fan integrals."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, factorial as fac
import json


@cache
def terminal(n, a, b):
    # u_n+b_n <=1, density b_n^(n-1). Normalize to total one.
    poly = defaultdict(F)
    for i in range(a + 1):
        for j in range(b + 1):
            # ((1-u)S+ux)^a (bT+(1-b)y)^b
            for k in range(i + 1):
                for l in range(b - j + 1):
                    order = a - i + k
                    p = n - 1 + j + l
                    poly[i, j] += (
                        (-1) ** (k + l)
                        * comb(a, i)
                        * comb(i, k)
                        * comb(b, j)
                        * comb(b - j, l)
                        * F(fac(order) * fac(p) * n * (n + 1), fac(order + p + 2))
                    )
    return poly


@cache
def step(n, h, a, c, i, j):
    # L_h=(1-u)S_h+u L_{h+1}, u-density (n+1-h)u^(n-h)
    left = comb(a, c) * (n + 1 - h) * F(fac(n - h + c) * fac(a - c), fac(n - h + a + 1))
    entries = []
    # (1-z)S_h+zx_{h+1}, (1-z)T_h+zy_{h+1}, density h(h+1) z (1-z)^(h-1)
    for r in range(i + 1):
        for s in range(j + 1):
            d = i - r + j - s
            right = (
                comb(i, r)
                * comb(j, s)
                * h
                * (h + 1)
                * F(fac(d + 1) * fac(r + s + h - 1), fac(i + j + h + 1))
            )
            entries.append((r, s, left * right))
    return entries


def original(x, y):
    n = len(x) - 1
    vals = {}
    for a in range(3):
        for b in range(3):
            vals[a, b] = {
                (i, j): u * x[n] ** (a - i) * y[n] ** (b - j)
                for (i, j), u in terminal(n, a, b).items()
            }
    for h in range(n - 1, 0, -1):
        new = {}
        for a, b in vals:
            p = defaultdict(F)
            for c in range(a + 1):
                for (i, j), v in vals[c, b].items():
                    for r, s, w in step(n, h, a, c, i, j):
                        p[r + a - c, s] += v * w * x[h] ** (i - r) * y[h] ** (j - s)
            new[a, b] = p
        vals = new
    return {
        k: sum(w * x[0] ** i * y[0] ** j for (i, j), w in p.items())
        for k, p in vals.items()
    }


def symmetric(x, k):
    return (
        F(sum(x) ** 2 + sum(i * i for i in x), len(x) * (len(x) + 1))
        if k == 2
        else F(sum(x), len(x)) if k else F(1)
    )


def beta(a, b, i, j):
    return F(
        fac(a + b - 1) * fac(a + i - 1) * fac(b + j - 1),
        fac(a - 1) * fac(b - 1) * fac(a + b + i + j - 1),
    )


@cache
def residual(z, a, b):
    n = len(z) - 1
    if not n:
        return z[0] ** (a + b)
    return sum(
        comb(b, j)
        * beta(1, n, j, b - j)
        * comb(a + j, i)
        * beta(2, n, i, a + j - i)
        * z[0] ** i
        * residual(z[1:], a + j - i, b - j)
        for j in range(b + 1)
        for i in range(a + j + 1)
    )


def difference():
    tests = 0
    for n in range(1, 13):
        for d in range(11):
            z = (1,) + (0,) * n
            value = sum(
                (-1) ** j * comb(d, j) * residual(z, d - j, j) for j in range(d + 1)
            )
            assert value == F(n * fac(d + 1) * fac(n + 1), (n + d) * fac(n + d + 1))
            tests += 1
    return tests


def test(n):
    m = n + 1
    x = tuple(range(1, m + 1))
    p = [sum(x) ** 2 - sum(i * i for i in x), -2 * (m - 1) * sum(x), m * (m - 1)]
    p = [v * F(fac(m - 2), 2) for v in p]
    sums = defaultdict(F)
    for z in permutations(x):
        for k, value in original(z, z).items():
            assert value == residual(z, *k)
            sums[k] += value
    for (i, j), v in sums.items():
        assert v == fac(m) * symmetric(x, i) * symmetric(x, j)
    value = sum(p[i] * p[j] * v for (i, j), v in sums.items()) / (m * fac(n) ** 3)
    assert value == F(m * m, 144)
    return [n, fac(m), str(value)]


def product(x):
    f = [1]
    for u in x:
        f = [a - u * b for a, b in zip([0] + f, f + [0])]
    return f


def ideal(x):
    m = len(x)

    def L(k, r):
        if r > k:
            return 0
        row = [1] + [0] * (k - r)
        for u in x:
            for j in range(1, len(row)):
                row[j] += u * row[j - 1]
        return row[-1] * F(fac(k) * fac(m - 1), fac(m - 1 + k - r))

    calls = 0
    for r in range(2 * m + 2):
        for root in set(x):
            f = product(x + tuple(sorted(set(x))) * max(0, r + 1 - m))
            sub = list(x + tuple(sorted(set(x))) * max(0, r + 1 - m))
            sub.remove(root)
            fail = product(sub)
            for g in (f, fail):
                vals = [
                    sum(v * L(k + j, r) for k, v in enumerate(g))
                    for j in range(2 * m + 3)
                ]
                assert any(vals) == (r < m - 1 or g == fail)
                calls += len(vals)
    return calls


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ordered_gap=difference(),
                raw_cross_checks=[test(i) for i in range(1, 5)],
                annihilator_checks=sum(
                    ideal(x)
                    for x in [
                        (1, 2),
                        (1, 2, 3),
                        (1, 2, 1),
                        (1, 2, 2, 1),
                        (0, 0, 1, 1, 2),
                        (1, 2, 1, 3, 3, 3),
                    ]
                ),
            ),
            indent=2,
        )
    )
