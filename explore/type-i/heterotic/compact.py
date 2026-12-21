"""K3 reduction by three independent internal curvature insertions."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from moments import (
    E2,
    E4,
    E6,
    LAST,
    ONE,
    add,
    charges,
    coefficients,
    combine,
    modular,
    mul,
    oscillators,
    partitions,
    power,
    scale,
)

# All q-series start at q^0; multiply by q first for an index with a simple pole.
D = partitions(24)
ROOT = (0,) * 6 + (1, -1)
ZERO = (0,) * 8


def series(*factors):
    v = ONE
    for factor in factors:
        v = mul(v, factor)
    return v


def insertion(values):
    # [u^2] on even polynomials of degree at most six, sampled at 0,1,2,3.
    return tuple(
        add(
            *(
                scale(c, values[u][j + 1])
                for u, c in enumerate((F(-49, 36), F(3, 2), F(-3, 20), F(1, 90)))
            )
        )
        for j in range(3)
    )


@cache
def coefficient(x, y, tangent):
    g = charges(x + y, True)
    return coefficients(combine(g, oscillators(tangent)), tangent)


def probe(x, y, t):
    assert len(t) == 3 and x[6] == x[7] and y[6] == y[7]

    def block(side):
        values = []
        for u in range(4):
            a = (u, -u) if side == 0 else (0, 0)
            z = [x, y]
            if side:
                z[side - 1] = tuple(k + u * j for k, j in zip(z[side - 1], ROOT))
            values.append(coefficient(*z, t + a))
        return insertion(values)

    tangent, left, right = map(block, range(3))
    return tuple(
        (scale(12, tangent[j]), scale(F(1, 2), left[j]), scale(F(1, 2), right[j]))
        for j in range(3)
    )


def background(x, y, t):
    a1, a2 = (sum(i * i for i in z) for z in (x, y))
    p, u = (sum(i**d for i in t) for d in (2, 4))
    return a1, a2, p, u


def prediction(x, y, t, k1, k2):
    a1, a2, p, u = background(x, y, t)
    a = a1 + a2
    N = 24 - k1 - k2
    w = F(k1 + k2, 24)
    Z = modular(a, u, 0, -3 * a1 * a2, p)
    expected = (
        scale(-w, series(E4, E6, D)),
        add(
            scale(w * a / 24, series(E6, E6, D)),
            (0, 3 * (k1 * a1 + k2 * a2)) + (0,) * (LAST - 1),
        ),
        scale(-w * (F(a * a, 1152) + F(u, 2880)), series(E4, E4, E6, D)),
    )
    return tuple(
        add(
            *(
                scale(
                    F(a - p, 24) ** r / factorial(r), mul(power(E2, r), expected[j - r])
                )
                for r in range(j + 1)
            ),
            scale(-F(N, 24), mul(E2, Z[j])),
        )
        for j in range(3)
    )


def evaluate(rows, k1, k2):
    return tuple(add(b, scale(k1, c), scale(k2, d)) for b, c, d in rows)


def check(x, y, t):
    rows = probe(x, y, t)
    a1, a2, p, u = background(x, y, t)
    z = F(p * p - u, 2)
    for k1, k2 in [(0, 0), (24, 0), (0, 24), (12, 12), (7, 11)]:
        assert evaluate(rows, k1, k2) == prediction(x, y, t, k1, k2)
    transfer = tuple(add(l, scale(-1, r)) for b, l, r in rows)
    assert not any(transfer[0])
    assert transfer[1] == (0, 3 * (a1 - a2)) + (0,) * (LAST - 1)
    assert transfer[2] == scale(F((a1 - a2) * (a1 + a2 - p), 8), (0,) + E2[:-1])
    total = 0
    for k1, k2 in product((0, *range(4, 25)), repeat=2):
        N = 24 - k1 - k2
        if N < 0:
            continue
        massless = [b[1] + k1 * c[1] + k2 * d[1] for b, c, d in rows]
        assert massless[0] == 240 - 30 * N
        wall = (8 - N) * F(p * p, 32) - N * (p * p - 4 * z) / 192
        for k, a in ((k1, a1), (k2, a2)):
            wall += (k - 12) * F(a * a, 8) - (k - 10) * F(p * a, 8)
        assert massless[2] == wall
        total += 1
    print(
        "a1 a2 p u",
        a1,
        a2,
        p,
        u,
        "charge sectors",
        total,
        "transfer degree 4 q^0..4",
        *map(str, transfer[2][1:6]),
    )
    return total


def wronskian():
    # A1 components with the q^(1/4) factor removed from the odd channel.
    e, o = [0] * (LAST + 1), [0] * (LAST + 1)
    for m in range(-2 * LAST, 2 * LAST + 1):
        if m * m <= LAST:
            e[m * m] += 1
        if m * (m + 1) <= LAST:
            o[m * (m + 1)] += 1
    lhs = add(
        mul(e, [(4 * n + 1) * t for n, t in enumerate(o)]),
        mul(o, [-4 * n * t for n, t in enumerate(e)]),
    )
    assert mul(lhs, partitions(6)) == scale(2, ONE)
    print("A1 Wronskian * 2 / eta^6", *scale(F(1, 2), mul(lhs, partitions(6))))


def main():
    wronskian()
    x = (1, -1, 0, 0, 0, 0, 0, 0)
    y = (2, 0, 0, 1, -1, 0, 1, 1)
    z = (-1, 2, 1, 1, 0, 3, -1, -1)
    cases = [
        (ZERO, ZERO, (0, 0, 0)),
        (x, ZERO, (0, 0, 0)),
        (ZERO, y, (1, 0, 0)),
        (x, y, (1, 1, 2)),
        (z, y, (2, -1, 0)),
        (y, z, (3, 2, 1)),
    ]
    count = sum(check(*case) for case in cases)
    assert count == 196 * len(cases)
    print(
        "direct insertions",
        len(cases) * 5 * 3 * (LAST + 1),
        "coefficients q^-1.." + str(LAST - 1),
        "and",
        count,
        "six-dimensional polynomials PASS",
    )
    print(
        "smooth scalar q^-1..3",
        *map(str, prediction(ZERO, ZERO, (0, 0, 0), 12, 12)[0][:5]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
