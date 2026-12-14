"""Exact bounded-order affine probes, recovery matrices and consecutive gaps."""

from fractions import Fraction as F
from math import comb, factorial, prod
from json import dumps

import sympy as s


def change(b):
    i, j, k = b
    return i + j + 2 * k, 2 * i + 4 * j + k, i + 2 * j + 3 * k


def grid(d):
    # Every transformed grid direction is positive and hence separates
    # the origin and points with strictly increasing coordinates.
    grid = [(i, j, 1) for i in range(d + 1) for j in range(d + 1 - i)]
    cols = [(i, j, d - i - j) for i, j, _ in grid]
    V = s.Matrix(
        [[prod(x**m for x, m in zip(change(b), a)) for a in cols] for b in grid]
    )
    C = s.Matrix([change(b) for b in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
    expected = prod(factorial(i) * factorial(j) for i, j, _ in grid) * abs(
        C.det()
    ) ** comb(d + 2, 3)
    assert abs(int(V.to_DM().det())) == expected
    # A product vanishing on all but the last point, before substitution.
    assert [prod(i - r for r in range(d)) for i, j, _ in grid] == [0] * (
        len(grid) - 1
    ) + [factorial(d)]
    return dict(order=d, directions=len(grid), separation=int(expected).bit_length())


def derivative_moment(c, j, n):
    return comb(n, j) * c ** (n - j) if n >= j else 0


def series(c, m, rmax):
    # Evaluate the angular moments of each power of an affine function.
    moments = [
        sum(
            x * derivative_moment(b, j, n)
            for b, terms in zip(c, m)
            for j, x in enumerate(terms)
        )
        for n in range(rmax + 1)
    ]
    values = [F(1)]
    for n in range(1, rmax + 1):
        values.append(
            sum((-1) ** (j - 1) * moments[j] * values[n - j] for j in range(1, n + 1))
            / n
        )
    return values


def recovery(n, d):
    c = [i**2 + i + 1 for i in range(n)]
    k = n * (d + 1)
    matrix = s.Matrix(
        [
            [derivative_moment(b, j, p) for b in c for j in range(d + 1)]
            for p in range(k)
        ]
    )
    expected = prod((x - y) ** ((d + 1) ** 2) for i, x in enumerate(c) for y in c[:i])
    assert int(matrix.to_DM().det()) == expected
    # Positive integral charges, and separately with an extra highest derivative.
    charges = [i % 3 + 1 for i in range(n)]
    N = sum(charges)
    m = [[a] + [0] * d for a in charges]
    calibrated = series(c, m, N + k)
    t = s.Symbol("t")
    poly = s.Poly(prod((1 + t * b) ** a for a, b in zip(charges, c)), t)
    assert all(x == poly.nth(j) for j, x in enumerate(calibrated))
    m[-1][-1] += 1
    perturbed = series(c, m, N + k)
    first = next(j for j in range(N + 1, N + k) if perturbed[j])
    return dict(points=n, order=d, K=k, rank=N, first_omitted=first)


def sharp(d, r):
    N = d * r
    # Normalize the degree-d moment so h=1.
    m = [[N] + [0] * (d - 1) + [(-1) ** (d - 1) * d]]
    result = series([7], m, N + d)
    assert all(result[i] == 0 for i in range(N + 1, N + d))
    assert result[-1] == F(1, factorial(r + 1))
    return dict(order=d, N=N, first=N + d, value=str(result[-1]))


if __name__ == "__main__":
    print(
        dumps(
            dict(
                grids=[grid(d) for d in range(1, 11)],
                recovery=[recovery(n, d) for n in range(1, 6) for d in range(1, 5)],
                sharp=[sharp(d, r) for d in range(2, 8) for r in range(1, 5)],
            ),
            indent=2,
        )
    )
