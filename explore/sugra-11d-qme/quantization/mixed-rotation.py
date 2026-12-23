"""Direct rotation invariants and rational ranks of all truncated blocks."""

from collections import Counter
from fractions import Fraction as F
from functools import cache

import sympy as sp


def invariants():
    z, radius, y, axis, norm = sp.symbols("z R y L U")
    k = axis + z**2 / 2
    j = norm * y - z * axis - z**3 / 3
    m = z**2 * radius + axis * (8 * radius + z * y) / 3 - 3 * norm * y**2 / 2
    relation = axis**2 - 2 * norm * (radius - z * y)

    def reduce(value):
        return sp.rem(value.expand(), relation, axis)

    assert not reduce(8 * k**3 - 9 * j**2 - 6 * norm * m)
    for value in (relation, k, j, m):
        d = norm * (
            value.diff(z) + y * value.diff(radius) - z * value.diff(axis)
        ) + axis * value.diff(y)
        assert not reduce(d)
    print("three axis invariants and cubic relation verified")


@cache
def monomials(weight):
    return [
        (weight - 4 * j - 3 * l, j, l)
        for j in range(weight // 4 + 1)
        for l in range((weight - 4 * j) // 3 + 1)
    ]


def columns(weight, n):
    # Test the original polynomial map (A,B) -> (C,E), modulo U^n.
    for power in range(n):
        for i, j, l in monomials(weight):
            yield {
                (power, 0, i - 1, j, l): i,
                (power, 0, i, j - 1, l + 1): j,
                (power, 1, i, j, l - 1): l,
            }
        for i, j, l in monomials(weight - 2):
            yield {
                (power, 0, i + 1, j, l): -1 - 2 * l,
                (power, 0, i, j + 1, l - 1): 2 * l,
                (power + 1, 1, i - 1, j, l): i,
                (power + 1, 1, i, j - 1, l + 1): j,
            }


def rank(weight, n):
    pivots = {}
    for entries in columns(weight, n):
        column = {key: F(val) for key, val in entries.items() if val and key[0] < n}
        while column:
            key = min(column)
            scale = column[key]
            if key not in pivots:
                pivots[key] = {a: b / scale for a, b in column.items()}
                break
            for a, b in pivots[key].items():
                value = column.get(a, 0) - scale * b
                if value:
                    column[a] = value
                else:
                    del column[a]
    return len(pivots)


def check():
    total = 0
    distribution = Counter()
    for weight in range(43):
        expected = [
            r // 2
            for r in range(2, (weight - 1) // 3 + 1)
            if (weight - 1 - 3 * r) % 4 == 0
        ]
        distribution.update(expected)
        rows = len(monomials(weight - 1)) + len(monomials(weight - 3))
        for n in range(1, max(expected, default=0) + 2):
            observed = rows * n - rank(weight, n)
            assert observed == sum(min(n, length) for length in expected)
            total += 1
    print("weights 0..42, rational truncation tests:", total)
    print("block exponents and multiplicities:", sorted(distribution.items()))


if __name__ == "__main__":
    invariants()
    check()
