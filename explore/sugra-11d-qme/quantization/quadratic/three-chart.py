"""Cubic root chart, frame products and weighted adjoint ranks."""

import runpy
from fractions import Fraction
from itertools import product
from pathlib import Path

adj = runpy.run_path(str(Path(__file__).with_name("adjacent.py")))
W = (3, 3, 3, 2, 2)


def samples():
    for a in (0, 3, 6):
        q = [((i, i), 1) for i in range(3)] + [((4, 3, 3), 1), ((3, 3, 3), a)]
        out = []
        for k in range(-3, 12):
            n, r = adj["rank"](adj["vectors"](W, k, q))
            u = adj["rank"](adj["forms"](W, k + sum(W) - 8, q))[1]
            assert n == r + u
            out.append(u)
        print("twice cubic y^3 coefficient", a, "vector kernel dimensions", *out)


def transgressions():
    for t, x in product(range(6), repeat=2):
        vals = (t + x, t, t - x, -t, -2 * t)
        p2, p3, p4, p5 = (sum(u**i for u in vals) for i in range(2, 6))
        assert p2 == 8 * t * t + 2 * x * x and p3 == -6 * t**3 + 6 * t * x * x
        assert p4 == 20 * t**4 + 12 * t * t * x * x + 2 * x**4
        # p4 mod p2 = 4t^4, p5 mod p2 = 50t^5
        assert p4 == (x * x + 2 * t * t) * p2 + 4 * t**4
        assert p5 == (5 * t * x * x - 10 * t**3) * p2 + 50 * t**5
        assert p3 == 3 * t * p2 - 30 * t**3
    print("p3,p4,p5 modulo p2 at t=1:", -30, 4, 50)


def weight(P, d, j, h):
    return Fraction(13 * P + 125 - 15 * (d - j - h), 10)


def degrees():
    frames = sorted(5 * x + 7 * y + 9 * z for x, y, z in product(range(2), repeat=3))
    for j in (0, 1):
        row = [
            (h, weight(55, 23, j, h)) for h in frames if weight(55, 23, j, h) % 2 == 0
        ]
        assert [h for h, w in row] == [[7], [14]][j]
        print("cover degree, frame degree, effective weight", j, *row[0])
    assert weight(45, 13, 0, 0) == Fraction(103, 2)
    print("lower fixed frame", weight(45, 13, 0, 0))


if __name__ == "__main__":
    transgressions()
    degrees()
    samples()
