"""Degree-eight exceptional index against the local obstruction, in both factors."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "heterotic"))
from moments import E4, LAST, add, discriminant, mul, partitions, scale, shells
from spin import orientation


def basis(x):
    a, b, c, d = (sum(v**m for v in x) for m in (2, 4, 6, 8))
    return d, c * a, b**2, b * a**2


def reflection():
    rows = []
    for k in (1, 2, 3, 5):
        x = (1,) * k + (0,) * (8 - k)
        y = tuple(v - F(k, 4) for v in x)
        assert sum(u * u for u in y) == k
        rows.append([v - u for u, v in zip(basis(x), basis(y))])
    det = sum(
        (-1) ** sum(i > j for i, j in combinations(p, 2))
        * prod(rows[i][p[i]] for i in range(4))
        for p in permutations(range(4))
    )
    assert det == F(-1913625, 262144)
    print("half-root reflection determinant", det)


def roots():
    for i, j in combinations(range(8), 2):
        for u, v in product((-1, 1), repeat=2):
            w = [0] * 8
            w[i], w[j] = u, v
            yield tuple(w)
    for w in product((-1, 1), repeat=8):
        if prod(w) == 1:
            yield tuple(F(v, 2) for v in w)


ROOTS = tuple(roots())


@cache
def octic(x):
    return sum(sum(u * v for u, v in zip(x, w)) ** 8 for w in ROOTS)


def radial(j):
    return F(prod(range(1, 2 * j, 2)) * 2**j, prod(range(8, 8 + 2 * j, 2)))


def homogeneous(j):
    return tuple(radial(j) * n**j * c for n, c in enumerate(E4))


@cache
def actual(x, j):
    row = [0] * (LAST + 1)
    for (n, z), count in shells(x).items():
        row[n] += count * z ** (2 * j)
    return scale(F(1, 4**j), row)


def check():
    reflection()
    assert len(ROOTS) == 240
    unit = 2 * factorial(8) * sum(prod(w) for w in ROOTS)
    assert unit == factorial(8)
    delta = discriminant()
    osc = partitions(24)
    primitive = mul(mul(orientation(8), E4), osc)
    assert primitive == (0, *E4[:-1])
    print("adjoint reflection difference", unit)
    print("sphere moments", *(radial(j) for j in range(5)))
    assert radial(4) * 240 == 30

    v = [(1,) * k + (0,) * (8 - k) for k in (0, 1, 2, 3, 4, 5, 8)]
    v.extend([(-1,) + (1,) * 7, (1, 2, 3, 4, 0, 0, 0, 0), (0, 1, -1, 1, -1, 1, 1, 1)])
    for x in v:
        a = sum(t * t for t in x)
        for j in range(5):
            want = scale(a**j, homogeneous(j))
            if j == 4:
                want = add(want, scale(octic(x) - 30 * a**4, delta))
            assert actual(x, j) == want
    print("one block, moments 0 to 8", len(v) * 5 * (LAST + 1))

    r = add(mul(homogeneous(4), E4), scale(-30, mul(delta, E4)))
    s = scale(comb(8, 2), mul(homogeneous(1), homogeneous(3)))
    t = scale(comb(8, 4), mul(homogeneous(2), homogeneous(2)))
    coeff = [mul(row, osc) for row in (r, s, t)]
    for x, y in product(v, repeat=2):
        a, b = (sum(z * z for z in w) for w in (x, y))
        # Direct eighth powers on two independent charge lattices.
        lhs = mul(
            osc,
            add(
                *(
                    scale(comb(8, 2 * j), mul(actual(x, j), actual(y, 4 - j)))
                    for j in range(5)
                )
            ),
        )
        rhs = add(
            scale(octic(x) + octic(y), primitive),
            scale(a**4 + b**4, coeff[0]),
            scale(a * b**3 + a**3 * b, coeff[1]),
            scale(a**2 * b**2, coeff[2]),
        )
        assert lhs == rhs
    print("two blocks, eighth moments", len(v) ** 2 * (LAST + 1))
    for label, row in zip(("a1^4+a2^4", "a1^3 a2+a1 a2^3", "a1^2 a2^2"), coeff):
        assert row[:2] == (0, 0)
        print(label, "q^1 to q^3", *row[2:5])
    assert F(35, 3) + 536 * F(7, 24) == 168
    obstruction = scale(168 * 240, primitive)
    assert obstruction[1] == unit and all(value > 0 for value in obstruction[1:])
    print(f"obstruction/(1-i), q^0 to q^{LAST - 1}", *obstruction[1:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
