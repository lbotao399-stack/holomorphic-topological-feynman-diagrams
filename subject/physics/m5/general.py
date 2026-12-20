"""Ordered three-sheet periods with an arbitrary neutral second input."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd

from sympy import Matrix, cancel, expand, symbols


def moments():
    x, y, a, b, c, d, e = symbols("u v A B C D E")
    U, V, R = 2 + a + c + e, 2 + b + d + e, 2 + a + b + e
    Q = U + V - e

    def divergence(f, g):
        return cancel(
            f.diff(x)
            + f * (a / x - c / (1 - x) + e / (x - y))
            + g.diff(y)
            + g * (b / y - d / (1 - y) + e / (y - x))
        )

    f, g = x * (1 - x), y * (1 - y)
    assert expand(divergence(f, g) - (R - U * x - V * y)) == 0
    assert expand(divergence(x * f, x * g) - x * (R + 1 - (U + 1) * x - V * y)) == 0
    third = (2 + a + e) * x - (1 + a) * y - (U + 1) * x**2 + (U - e) * x * y
    assert expand(divergence((x - y) * f, x * 0) - third) == 0
    # V [v-u] and V Q (U+1) [uv-u²] in the basis [1],[u].
    one, first = Matrix([1, 0]), Matrix([0, 1])
    other = R * one - U * first
    both = (1 + b) * V * first + (1 + a) * other
    move = Matrix.hstack(
        other - V * first, (U + V + 1) * both - (R + 1) * V * Q * first
    )
    assert expand(-move.det() - V * (1 + e) * R * (2 + c + d + e)) == 0
    print("divergences", 3, "determinant ratio (1+E) R (2+C+D+E) / ((U+1) V (U+V-E))")


def currents():
    p, kappa, d, q, r, a, b, t, z, x, y = symbols("p kappa d q1 q2 a b t z A B")

    def cubic(j, k):
        return expand(
            -(j**2) * k
            - j * k**2
            - d * (3 * j * k.diff(z) + j.diff(z) * k + 2 * k * k.diff(z)) / 2
            - d**2 * k.diff(z, 2) / 2
        )

    incoming = cubic(q / z + x, r / z + y).coeff(z, -2)
    outgoing = cubic(q / z + x / z**2, r / z + y / z**2).coeff(z, -4)
    D1, D2 = outgoing.coeff(x), outgoing.coeff(y)
    L = expand(((2 * q + r) * x + (q + 2 * r) * y) / kappa)
    det = L.coeff(x) * incoming.coeff(y) - L.coeff(y) * incoming.coeff(x)
    assert expand(kappa * det - (q + 2 * r) * (r - q) * (2 * q + r - d)) == 0
    print("level-one determinant times kappa", "(q1+2q2)(q2-q1)(2q1+q2-d)")
    assert expand(D1 - r * (-2 * q - r + 5 * d / 2)) == 0
    assert (
        expand(D2 - (-(q**2) - 2 * q * r + 7 * d * q / 2 + 3 * d * r - 3 * d**2)) == 0
    )
    U, V = 2 - t * (a + 2), 2 - t * (b + 2)
    scale = (-p * (V * D1 - (U + V) * D2)).subs(
        {q: p * (2 * a + b) / 3, r: p * (b - a) / 3, d: p * (1 - t) / t}
    )
    assert expand(t**2 * scale + p**3 * U * V * (3 - t * (a + b + 3))) == 0
    print("transmitted W_1 determinant factor", "(c')^3 U (3-t(a+b+3)) / t^2")
    assert cancel((-p * D2).subs({q: p, r: 0}) - p * (p - 2 * d) * (p - 3 * d / 2)) == 0


def gamma(n):
    return factorial(n - 1)


def beta(i, j):
    return Fraction(gamma(i) * gamma(j), gamma(i + j))


def ordered(a, b, c, d, e):
    # Substitute u=xv and use the finite binomial expansion of (1-xv)^c.
    return sum(
        (-1) ** i * comb(c, i) * beta(a + i + 1, e + 1) * beta(2 + a + b + i + e, d + 1)
        for i in range(c + 1)
    )


def integer_moments():
    checked = 0
    for a, b, c, d, e in product(range(4), repeat=5):
        left = ordered(a, b, c, d, e)
        right = ordered(b, a, d, c, e)
        det = left * ordered(b, a + 1, d, c, e) - right * ordered(a + 1, b, c, d, e)
        U, V, R = 2 + a + c + e, 2 + b + d + e, 2 + a + b + e
        numerator = (
            gamma(1 + a)
            * gamma(1 + b)
            * gamma(1 + c)
            * gamma(1 + d)
            * gamma(1 + e)
            * gamma(R)
            * gamma(2 + c + d + e)
        )
        denominator = gamma(U + 1) * gamma(V) * gamma(U + V - e)
        assert det == Fraction(numerator, denominator)
        checked += 1
    print("exact integer chamber determinants", checked)


def regular(*args):
    return all(value > 0 or value.denominator != 1 for value in args)


def alcoves():
    counts = Counter()
    moves = ((1, 0), (-1, 1), (0, -1))
    for M in range(4, 51):
        if gcd(3, M) != 1:
            continue
        t = Fraction(3, M + 3)
        d = (1 - t) / t  # p=1
        for a in range(M + 1):
            for b in range(M - a + 1):
                if (a - b) % 3:
                    continue
                labels = (a, b, M - a - b)
                out = Counter()
                for i, j in moves:
                    if min(a + i, b + j, M - a - b - i - j) < 0:
                        continue
                    for u, v in moves:
                        h, k = a + i - u, b + j - v
                        if min(h, k, M - h - k) >= 0:
                            out[h, k] += 1
                out[a, b] -= 1
                diag = sum(x > 0 for x in labels) - 1
                assert out[a, b] == diag
                hh = Fraction(a * a + a * b + b * b - M * (a + b), M + 3)
                for i, j in ((2, -1), (-1, 2), (1, 1), (-2, 1), (1, -2), (-1, -1)):
                    h, k = a + i, b + j
                    possible = min(h, k, M - h - k) >= 0
                    assert out[h, k] == int(possible)
                    if possible:
                        counts["root"] += 1
                        assert hh != Fraction(
                            h * h + h * k + k * k - M * (h + k), M + 3
                        )
                        if i < 0 and j < 0 or min(i, j) == -2:
                            i, j, aa, bb = -j, -i, k, h
                        else:
                            aa, bb = a, b
                        if (i, j) != (1, 1):
                            m = bb if i == 2 else aa
                            assert 0 < m < M and regular(
                                1 - t * m, 1 - t, 2 - t * (m + 1)
                            )
                if diag == 0:
                    assert a == b == 0
                    counts["vacuum"] += 1
                    continue
                assert all((t * i).denominator != 1 for i in (a, b, a + b + 1, 3) if i)
                if diag == 2:
                    counts["interior"] += 1
                    assert regular(
                        1 - t * a,
                        1 - t * b,
                        1 - t,
                        2 - t * (a + b + 1),
                        2 - 3 * t,
                        2 - t * (a + 2),
                        2 - t * (b + 2),
                        3 - t * (a + b + 3),
                    )
                    continue
                if min(a, b) == 0:
                    counts["finite wall"] += 1
                    m = max(a, b)
                    assert regular(
                        1 - t, 2 - 2 * t, 1 - t * m, 2 - 3 * t, 3 - t * (m + 3)
                    )
                else:
                    counts["affine wall"] += 1
                    assert 4 * d - M == d and 2 - t * (a + b + 1) == 2 * t - 1
                    assert 2 * t - 1 - t - t + 1 == 0
                    for m in (a, b):
                        assert regular(
                            2 * t - 1, 1 - t, t, 1 - t * m, 2 - 3 * t, 3 - t * (m + 3)
                        )
    print("coprime three-sheet tests through M=50", sorted(counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    moments()
    currents()
    integer_moments()
    alcoves()
