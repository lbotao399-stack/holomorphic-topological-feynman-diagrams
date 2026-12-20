"""Direct Wick functions for the comparison of the two ordered stacks."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, prod


def binomial(a, k):
    return prod(a - i for i in range(k)) / F(factorial(k))


def derivative(poly):
    out = defaultdict(F)
    for mon, coeff in poly.items():
        for i, r in enumerate(mon):
            key = tuple(sorted(mon[:i] + (r + 1,) + mon[i + 1 :]))
            out[key] += coeff
    return out


def sheet(order, limit):
    # B_s = exp(-phi) partial^s exp(phi). Labels are orders on partial phi.
    bell = {(): F(1)}
    factors = {}
    for s in range(limit + 1):
        poly = bell
        for h in range(limit + 1 - s):
            factors[s, h] = poly
            poly = derivative(poly)
        new = derivative(bell)
        for mon, value in bell.items():
            new[(0,) + mon] += value
        bell = new

    @lru_cache(None)
    def increment(left_power, drop):
        result = defaultdict(F)
        for s in range(drop + 1):
            mult = binomial(order, s) * binomial(left_power, drop - s)
            if mult:
                for mon, value in factors[s, drop - s].items():
                    result[mon] += mult * value
        return tuple((mon, x) for mon, x in result.items() if x)

    return increment


def stack(count, order, level, points, limits):
    arity = len(limits)
    zeros = (0,) * arity
    increment = sheet(order, max(limits))

    @lru_cache(16384)
    def wick(mons):
        n = [len(m) for m in mons]
        if not sum(n):
            return 1
        if sum(n) % 2 or max(n) * 2 > sum(n):
            return 0
        i = next(k for k in range(arity) if n[k])
        r = mons[i][0]
        left = list(mons)
        left[i] = mons[i][1:]
        value = F(0)
        for j in range(i + 1, arity):
            for t, s in enumerate(mons[j]):
                left[j] = mons[j][:t] + mons[j][t + 1 :]
                pair = F(
                    (-1) ** r * factorial(r + s + 1),
                    (points[i] - points[j]) ** (r + s + 2),
                )
                value += level * pair * wick(tuple(left))
                left[j] = mons[j]
        return value

    def on_sheet(j, prev, delta):
        # Different insertion points can carry different prefix orders.
        if delta == zeros:
            return 1
        if sum(h != 0 for h in delta) < 2:
            return 0
        choices = [increment(order * j - r, h) for r, h in zip(prev, delta)]
        return sum(
            prod(value for _, value in terms) * wick(tuple(m for m, _ in terms))
            for terms in product(*choices)
        )

    table = {zeros: F(1)}
    for j in range(count):
        nxt = defaultdict(F)
        for prev, coeff in table.items():
            if coeff:
                for h in product(*(range(k - r + 1) for r, k in zip(prev, limits))):
                    entry = on_sheet(j, prev, h)
                    if entry:
                        key = tuple(r + t for r, t in zip(prev, h))
                        nxt[key] += coeff * entry
        table = {k: x for k, x in nxt.items() if x}
    wick.cache_clear()
    increment.cache_clear()
    return table


def compare(N, M, limits):
    a = F(M, N)
    z = (-3, 0, 2, 7)[: len(limits)]
    fractional = stack(N, a, a + 1, z, limits)
    ordinary = stack(M, F(1), a * (a + 1), z, limits)
    assert fractional == ordinary
    assert all(max(key) <= M for key in fractional)
    # A nonzero first-current pair fixes its overall level on both sides.
    first = (1, 1) + (0,) * (len(z) - 2)
    assert fractional[first] == N * a**2 * (a + 1) / (z[0] - z[1]) ** 2
    print(
        "N",
        N,
        "M",
        M,
        "limits",
        limits,
        "Wick entries",
        prod(1 + h for h in limits),
        "nonzero",
        len(fractional),
        "absolute sum",
        sum(map(abs, fractional.values())),
    )


def telescoping():
    # In an integral block the inverse map is scalar conjugation on each
    # sheet. Keep derivatives of a common current, without contracting it.
    trials = 0
    for m in range(1, 9):
        alpha = F(1, m)
        inc = sheet(alpha, 8)
        polys = [{(): F(1)}] + [{} for _ in range(8)]
        for j in range(m):
            nxt = [defaultdict(F) for _ in polys]
            for r, p in enumerate(polys):
                for h in range(9 - r):
                    for y, c in inc(j * alpha - r, h):
                        for x, value in p.items():
                            nxt[r + h][tuple(sorted(x + y))] += value * c
            polys = [{w: x for w, x in entry.items() if x} for entry in nxt]
        assert polys == [{(): 1}, {(0,): 1}] + [{}] * 7
        trials += 1
    print("inverse blocks", trials, "all derivative terms through drop eight")


if __name__ == "__main__":
    telescoping()
    for N, M in [(1, 3), (2, 3), (3, 2), (3, 4), (4, 3), (4, 6), (6, 4), (3, 5)]:
        for limits in [(6, 6), (4, 3, 3), (2, 2, 2, 2)]:
            compare(N, M, limits)
