"""Exact ratios (1) for ordered networks. A leaf is its nonnegative mark count."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import comb, factorial, prod


def beta(a, b):
    return Fraction(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def replacement(tree, H=3, n=6):
    """Return effective length, added loops, marks, absolute multiplier for unit basis."""

    def visit(node):
        if isinstance(node, int):
            assert node >= 0
            return 1, 0, node, Fraction(1)
        A, B = node
        a, i, u, x = visit(A)
        b, j, v, y = visit(B)
        if a + b <= H:
            return a + b, i + j, u + v, x * y * beta(a, b)
        return (
            a + b - H,
            i + j + 1,
            u + v,
            x * y * beta(H - a + 1 + i + u, H - b + 1 + j + v),
        )

    length, loops, marks, integral = visit(tree)
    tilt = prod(Fraction(H - length + 1 + j, H + n + j) for j in range(loops + marks))
    return length, loops, marks, factorial(length - 1) * integral * tilt


@cache
def expressions(size):
    if size == 1:
        return (0,)
    return tuple(
        (a, b)
        for k in range(1, size)
        for a in expressions(k)
        for b in expressions(size - k)
    )


def census(H, size):
    totals = []
    for E in range(1, size + 1):
        L = (E - 1) % H + 1
        r = (E - L) // H
        factors = []
        for tree in expressions(E):
            length, loops, marks, factor = replacement(tree, H)
            assert (length, loops, marks) == (L, r, 0) and factor > 0
            factors.append(factor)
        assert len(factors) == comb(2 * E - 2, E - 1) // E
        digest = sha256(" ".join(map(str, factors)).encode()).hexdigest()
        totals.append(
            dict(
                H=H,
                edges=E,
                length=L,
                loops=r,
                expressions=len(factors),
                distinct=len(set(factors)),
                low=str(min(factors)),
                high=str(max(factors)),
                digest=digest,
            )
        )
    return totals


if __name__ == "__main__":
    rows = []
    for tree in [
        ((0, 0), (0, 0)),
        ((1, 1), (1, 1)),
        ((0, 2), (3, 0)),
        (((1, 2), (0, 1)), ((2, 1), (1, 3))),
        (((1, 0), (1, 0)), (((0, 1), 0), ((1, 1), 0))),
    ]:
        L, r, m, f = replacement(tree)
        rows.append(
            dict(expression=tree, length=L, added_loops=r, marks=m, ratio=str(f))
        )
    print(
        json.dumps(
            dict(samples=rows, census=[x for H in (2, 3, 4) for x in census(H, 10)]),
            indent=2,
        )
    )
