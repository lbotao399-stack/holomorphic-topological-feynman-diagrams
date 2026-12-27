"""Real wave packets which separate the high-area responses in the reduced theory."""

import sys
from fractions import Fraction as Q
from math import ceil, comb, factorial, floor
from pathlib import Path

from sympy import Matrix, Rational, expand, sqrt, symbols

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from edge_moments import atan


def saturation():
    p = Matrix(symbols("p1 p2", real=True))
    q = Matrix(symbols("q1 q2", real=True))
    a = symbols("a", positive=True)
    b = a / (2 * sqrt(3))
    rot = Matrix([[-1, -sqrt(3)], [sqrt(3), -1]]) / 2
    assert rot**3 == Matrix.eye(2) and rot.T * rot == Matrix.eye(2)

    def norm(v):
        return v.dot(v)

    x = p[0] * q[1] - p[1] * q[0]
    assert (
        expand(
            b * (norm(p) + norm(q) + norm(p + q)) - a * x - 2 * b * norm(q - rot * p)
        )
        == 0
    )
    sub = dict(zip(q, rot * p, strict=True))
    assert expand(x.subs(sub) - sqrt(3) * norm(p) / 2) == 0
    assert (
        expand(
            sum(norm(v) ** 2 for v in (p, q, p + q)).subs(sub) / 4 - x.subs(sub) ** 2
        )
        == 0
    )
    assert expand(1 / (2 * b * sqrt(3) * a) - 1 / a**2) == 0
    print("critical Gaussian square, three equal norms, measure prefactor pi^2/a^2")


def packets():
    for m in range(1, 33):
        lag = [Q((-1) ** i * comb(m + 1, m - i), factorial(i)) for i in range(m + 1)]
        for j in range(65):
            val = sum(c * factorial(j + 1 + i) for i, c in enumerate(lag))
            assert val == (-1) ** m * comb(j, m) * factorial(j + 1)
    print("Laguerre moments", 32, "orders checked to degree", 64)
    T, h = symbols("T h")
    lag = 4 - 6 * T + 2 * T**2 - T**3 / 6
    assert expand(T * (1 - lag / 4) - Rational(3, 2) * T**2 * (1 - T / 6) ** 2) == 0

    def weight(j):
        return factorial(j + 2) * h**2 - 2 * factorial(j + 3) * h + factorial(j + 4)

    assert expand(weight(1) - 2 * weight(0) - 2 * (h - 6) ** 2) == 0
    for j in range(65):
        relative = Q(
            int(weight(j).subs(h, 6)), int(weight(0).subs(h, 6)) * factorial(j + 1)
        )
        assert relative == 1 + Q(comb(j, 3), 4)
    print("matching node 6, responses at j=0,1,2,3")
    for c in (Q(0), Q(1, 5), Q(1, 4)):
        print("mix", c, *(factorial(j + 1) * (1 + c * comb(j, 3)) for j in range(4)))


def bounds():
    def row(f, name):
        lines = (here / f).read_text().splitlines()
        (entry,) = [
            x[len(name) :]
            for x in lines
            if x.startswith(name) and not x.startswith(name + "+")
        ]
        return list(map(Q, entry.split()))

    l1, d, e = row("edge_moments.log", "L1 and L2 ")
    e2 = row("edge_moments.log", "E2 1/10 ")
    e4 = row("edge_moments.log", "E4 ")
    assert l1 == Q(1, 10)
    l3 = [v / 10**20 for v in row("edge_six.log", "L3 times 10^20 ")]
    p2 = (
        (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2,
        (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2,
    )
    insertion4 = l1 * e2[0] / 2
    drop4 = 6 * insertion4 - 2 * l1**2
    assert drop4 == Q(-21, 2860)
    print("log degree 4, lower contacts alone", drop4)
    out = {}

    def record(key, x):
        out.setdefault(key, []).append(x)

    for p in p2:
        l2 = d + e * p
        assert l2 == insertion4 - 2 * (e4[0] + p * e4[1])
        K = (l2 * e2[1] + l1**2 * e2[2] - 4 * l1 * (e4[2] + p * e4[3])) / 3
        full4 = 6 * l2 - 2 * l1**2
        assert full4 > 0
        record("log degree 4, full", full4)
        for c in (Q(1, 5), Q(1, 4)):
            mix = 24 * (1 + c)
            offset = 12 * l1 * l2 - 8 * l1**3 / 3
            drop6 = offset - mix * K
            assert drop6 > 0
            record(f"log degree 6, mix {c}, lower contacts alone", drop6)
            for v in l3:
                full6 = offset - mix * v
                assert full6 < 0
                record(f"log degree 6, mix {c}, full", full6)
                if c == Q(1, 4):
                    record("5D log degree 4, full", full4 / 256)
                    record("5D log degree 6, full", -full6 / 4096)
                    record("5D degree 6, ratio of packets", 6 * v / 4096)
    for key, v in out.items():
        print(key, "times 10^15", floor(min(v) * 10**15), ceil(max(v) * 10**15))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    saturation()
    packets()
    bounds()
