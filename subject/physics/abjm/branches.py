"""Reciprocal degeneration and finite handle limits for U(1)_5 x U(2)_{-4}."""

from itertools import product
from math import comb

from sympy import I, Matrix, Poly, Rational, S, cancel, expand, symbols

from twist import regular_pairs


def count(k, h, n):
    return sum(
        comb(2, j) * comb(k, n - j) * abs(k + h - j * k)
        for j in range(3)
        if 0 <= n - j <= k
    )


def cases():
    assert count(4, 1, 2) == 41
    for k, h in product(range(1, 15), range(16)):
        for n in range(k + 4):
            # Dual of the second node has levels h-k,k.
            dual = sum(
                comb(2, j) * comb(k, k + 2 - n - j) * abs(h - k + j * k)
                for j in range(3)
                if 0 <= k + 2 - n - j <= k
            )
            assert count(k, h, n) == dual
    print(
        "All ranks along the second node for k = 1,...,14 and h = 0,...,15: complement counts passed"
    )
    print("U(1)_5 x U(n)_{-4}, n = 0,...,6:", [count(4, 1, n) for n in range(7)])


def limits():
    a, b, x, w, k, h = symbols("a b x w k h")
    D, E, R, T = symbols("D E R T")
    J = Matrix([[k + h, -k, -k], [-R, R - k * D, 0], [-T, 0, T - k * E]])
    assert not expand(J.det().subs({R: 0, T: 0}) - (k + h) * k * k * D * E)
    assert not expand(J.det().subs({D: 0, T: 0}) + h * R * k * E)
    assert not expand(J.det().subs({D: 0, E: 0}) - (h - k) * R * T)
    assert not expand(
        J.det().subs({k: 4, h: 1}) + 3 * R * T + 4 * (R * E + T * D) - 80 * D * E
    )

    # At poles v/x in {a,b}, use the scaled Jacobian rows. Remaining
    # regular colours satisfy w^4=1. The vector Vandermonde is explicit.
    def H(x, vs, poles):
        vand = (1 - vs[0] / vs[1]) * (1 - vs[1] / vs[0])
        elements = [
            (1 - v**4) * (2 * v / x - a - b)
            if i < poles
            else -4 * (v / x - a) * (v / x - b) / (v / x)
            for i, v in enumerate(vs)
        ]
        return cancel(
            (5 - 4 * poles)
            * elements[0]
            * elements[1]
            / (vand * a * b * (vs[0] * vs[1]) ** 2)
        )

    single = H(a**4, [a**5, w], 1)
    assert not cancel(
        single
        - 4
        * (a - b)
        * (1 - a**20)
        * (w - a**4 * b)
        / (a * b * a**9 * w**2 * (w - a**5))
    )
    fourth = (S.One, -S.One, I, -I)
    assert not cancel(
        sum(single.subs(w, v) for v in fourth) - 16 * (a - b) ** 2 / (a * b)
    )
    both = H(x, [a * x, b * x], 2)
    assert not cancel(
        both + 3 * (1 - a**4 * x**4) * (1 - b**4 * x**4) / (a * b * x**2) ** 2
    )
    # The two-pole branches have x^3=(ab)^(-4).
    single_values = [
        single.subs({a: j, b: k, w: u}) for j, k in [(2, 3), (3, 2)] for u in fourth
    ]
    double = both.subs({a: 2, b: 3})
    for m, (positive, negative) in enumerate(regular_pairs()):
        first = expand(sum(val**m for val in single_values))
        polynomial = Poly(cancel(double**m * x ** (4 * m)), x)
        second = sum(
            3 * c * Rational(1, 6**4) ** ((degree - 4 * m) // 3)
            for (degree,), c in polynomial.terms()
            if (degree - 4 * m) % 3 == 0
        )
        regular = positive + (-1) ** m * negative
        total = regular + first + second
        if m == 0:
            assert (regular, first, second, total) == (30, 8, 3, 41)
        if m == 1:
            assert (
                regular == -2900
                and first == Rational(16, 3)
                and second == Rational(97, 4)
            )
            assert total == Rational(-34445, 12)
        print("genus", m + 1, "continued regular sum", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    cases()
    limits()
