"""Absolute four-wave estimates and Gaussian packet tests in two dimensions."""

from itertools import combinations, product
from math import comb

from sympy import Matrix, diff, erf, exp, pi, simplify, sqrt, symbols
from sympy import Rational as Q


def interpolation():
    for x, z in product((Q(1, 8), Q(1, 4)), (Q(1, 3), Q(1, 2))):
        waves = ((-z, -x), (1, 0), (0, 1), (z - 1, x - 1))

        def area(p, q):
            return p[0] * q[1] - p[1] * q[0]

        assert all(area(a, b) for a, b in combinations(waves, 2))
        assert area(waves[0], waves[3]) == z - x
        assert [sum(max(i, 0) for i in c) for c in zip(*waves, strict=True)] == [1, 1]
        assert abs(16 * x - 3) == 1 and abs(12 * z - 5) == 1
    for c, d in ((16, -3), (12, -5)):
        previous, current = [1], [d, c]
        for i in range(1, 101):
            assert sum(map(abs, current)) <= 39**i
            new = [0] * (i + 2)
            for j, w in enumerate(current):
                new[j] += 2 * d * w
                new[j + 1] += 2 * c * w
            for j, w in enumerate(previous):
                new[j] -= w
            previous, current = current, new
    for n in range(2, 203, 2):
        assert sum(comb(n, k) for k in range(n + 1)) == 2**n
    print("four corners verified, both Chebyshev coefficient bounds through degree 100")


def gaussian():
    a, b, c, h, v, r = symbols("a b c h v r", positive=True)
    p = Matrix(symbols("p1 p2", real=True))
    k = Matrix(symbols("k1 k2", real=True))
    rot = Matrix([[0, -1], [1, 0]])
    x = (rot * p).dot(k)
    rate = (b * c - a * a / 4) / (b + c)
    for sign in (-1, 1):
        delta = p - (c * k - sign * a * rot * k / 2) / (b + c)
        assert (
            simplify(
                -b * p.dot(p)
                - c * (k - p).dot(k - p)
                + sign * a * x
                + (b + c) * delta.dot(delta)
                + rate * k.dot(k)
            )
            == 0
        )
    # Integrate the normal coordinate on the positive area half-plane.
    # Its signed shift is g in normalized Gaussian units.
    g = a * r / (2 * sqrt(b + c))
    term = erf(v - g) - erf(v + g)
    assert (
        simplify(
            diff(term, v) * sqrt(pi) / 2 - (exp(-((v - g) ** 2)) - exp(-((v + g) ** 2)))
        )
        == 0
    )
    assert simplify(term.subs(v, 0) + 2 * erf(g)) == 0
    assert simplify((h + rate) * (b + c) - (b * c + b * h + c * h - a**2 / 4)) == 0
    assert simplify((h + rate).subs({h: b, c: b}) - (12 * b * b - a * a) / (8 * b)) == 0
    assert simplify(2 * rate.subs(c, b) - (4 * b * b - a * a) / (4 * b)) == 0
    D = b * c + b * h + c * h
    decay = h + rate
    width = a / (2 * sqrt(b + c))
    radial = pi / (a * (b + c)) * pi * width / (decay * sqrt(decay + width**2))
    assert simplify(radial - pi**2 / (2 * sqrt(D) * (D - a**2 / 4))) == 0
    print(
        "Gaussian shifts, odd half-line integral and both common-width thresholds verified"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    interpolation()
    gaussian()
