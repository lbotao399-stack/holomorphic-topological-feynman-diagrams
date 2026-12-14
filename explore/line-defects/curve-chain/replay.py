"""Dirichlet, exterior and jet checks for curved chains."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
from random import Random
import sys
import json
from flint import fmpz_mat, fmpq, fmpq_mat
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_gauge import published


def network():
    total = 0
    for n in range(2, 13):
        lengths = [(e + 1) * (n + 2 - e) + e**2 for e in range(n + 1)]
        T = sum(lengths)
        incidence = fmpq_mat(
            [
                [int(j == i + 1) - int(j == i) for j in range(n + 2)]
                for i in range(n + 1)
            ]
        )
        w = fmpq_mat(
            [
                [fmpq(int(i == j), lengths[i]) for j in range(n + 1)]
                for i in range(n + 1)
            ]
        )
        lap = incidence.transpose() * w * incidence
        lap0 = fmpq_mat([[lap[i + 1, j + 1] for j in range(n)] for i in range(n)])
        factor = 1
        for e in lengths:
            factor *= e
        assert lap0.det() == fmpq(T, factor)
        C = lap0.inv()
        mean = C * fmpq_mat([[-lap[i + 1, j] for j in (0, n + 1)] for i in range(n)])
        for i in range(n):
            u = fmpq(sum(lengths[: i + 1]), T)
            assert mean[i, 1] == u and mean[i, 0] == 1 - u
            for e in range(n + 1):
                value = (C[i, e] if e < n else 0) - (C[i, e - 1] if e else 0)
                assert value == lengths[e] * (int(e <= i) - u)
                total += 1
    return total


def contraction(X, Y):
    return sum(a * b for a, b in zip(X, Y))


def raw(edges, a, b, forms):
    n = len(edges) - 1
    M = []
    for e, E in enumerate(edges):
        for k in range(3):
            M.append(
                [int(i == e) * E[k] for i in range(n + 1)]
                + [
                    int(i == k) * (int(e == j) - int(e == j + 1))
                    for j in range(n)
                    for i in range(3)
                ]
                + [int(e == n) * b[k] - int(e == 0) * a[k]]
            )
    for j, F in forms:
        M.append(
            [0] * (n + 1)
            + [int(l == j) * F[k] for l in range(n) for k in range(3)]
            + [0]
        )
    return fmpz_mat(M).det()


def matrix(edges, a, b, forms):
    D = [[E[k] for E in edges] + [b[k] - a[k]] for k in range(3)]
    for j, F in forms:
        D.append(
            [-int(i <= j) * contraction(E, F) for i, E in enumerate(edges)]
            + [contraction(a, F)]
        )
    return D


def signatures():
    rng = Random(348)

    def vector():
        return [rng.randint(-19, 19) for j in range(3)]

    count = nonzero = transverse = 0
    for n in range(2, 12):
        for r in range(48):
            edges = [vector() for e in range(n + 1)]
            a, b = vector(), vector()
            forms = [(rng.randrange(n), vector()) for _ in range(n - 1)]
            value = fmpz_mat(matrix(edges, a, b, forms)).det()
            assert value == raw(edges, a, b, forms)
            nonzero += int(value != 0)
            count += 1
        # Exact polynomial interpolation through degree n+1, using derivative symbols
        # divisible by the common denominator of the ordered simplex point.
        for j in range(n):
            forms = [(i, [1, 0, 0]) for i in range(n) if i != j]
            p = n - 2 * j + 1
            delta = [p] + vector()[1:]
            a, b = vector(), vector()
            g = [[0] + vector()[1:] for i in range(n)]
            for T in range(n + 2):
                edges = [
                    [
                        delta[k]
                        + T
                        * sum(
                            ((n + 1) * int(e <= i) - i - 1) * g[i][k] for i in range(n)
                        )
                        for k in range(3)
                    ]
                    for e in range(n + 1)
                ]
                answer = fmpz_mat(matrix(edges, a, b, forms)).det()
                h = [
                    (b[0] - a[0]) * delta[k]
                    - p * (b[k] - a[k])
                    - T
                    * sum(((n - i) * a[0] + (i + 1) * b[0]) * g[i][k] for i in range(n))
                    for k in range(3)
                ]
                expected = (
                    (-1) ** (n + j + 1)
                    * p ** (n - 1)
                    * T
                    * (n + 1)
                    * (g[j][1] * h[2] - g[j][2] * h[1])
                )
                assert answer == expected
                transverse += 1
    return {"exterior": count, "nonzero": nonzero, "transverse": transverse}


@lru_cache(maxsize=None)
def ordered(a, b, c, d):
    # s_1^a(1-s_1)^b s_2^c(1-s_2)^d
    return sum(
        Fraction(
            (-1) ** (i + j) * comb(b, i) * comb(d, j), (a + i + 1) * (2 + a + c + i + j)
        )
        for i in range(b + 1)
        for j in range(d + 1)
    )


@lru_cache(maxsize=None)
def terms(r, m, k):
    return [
        (i, k - i, comb(r, i) * comb(m, k - i))
        for i in range(max(0, k - m), min(r, k) + 1)
    ]


def straight(hol, bar):
    r, t, m, n = hol
    k, h, l, j = bar
    result = [0, 0]
    for sign, A, B, C, D in [(r * n, r - 1, t, m, n - 1), (-t * m, r, t - 1, m - 1, n)]:
        if not sign or (A + C, B + D) != (k + l, h + j):
            continue
        for x, y in product(terms(A, C, k), terms(B, D, h)):
            i = x[0] + y[0]
            a = A + B - i
            b = x[1] + y[1]
            c = C + D - b
            pref = Fraction(-sign * x[2] * y[2], 16)
            result[0] += pref * ordered(a, i + 1, c, b)
            result[1] += pref * ordered(a + 1, i, c, b)
    return tuple(result)


def poles():
    count = 0
    for d in range(2, 9):
        for r in range(d + 1):
            for t in range(d - r + 1):
                for m in range(d - r - t + 1):
                    n = d - r - t - m
                    for k, h in product(range(r + m), range(t + n)):
                        hol, bar = (r, t, m, n), (k, h, r + m - 1 - k, t + n - 1 - h)
                        assert straight(hol, bar) == published(hol, bar)
                        count += 1
    return count


def curvature():
    p, R, T, x, y, s, t = sp.symbols("p R T x y s t")
    g = [[x, 0, 0], [0, 0, y]]
    delta = [p, R * p, 0]
    edges = [
        [
            delta[k] + T * ((int(e == 0) - s) * g[0][k] + (int(e <= 1) - t) * g[1][k])
            for k in range(3)
        ]
        for e in range(3)
    ]
    K = sp.Symbol("K")
    M = matrix(edges, [1, 0, 0], [1, K * p, 0], [(0, [1, 0, 0])])
    poly = sp.Poly(sp.Matrix(M).det(), x, y, T)
    bare = poly.coeff_monomial(x**0 * y * T)
    high = 2 * poly.coeff_monomial(x**2 * y * T**3)
    logarithm = sp.integrate(high, (t, s, 1), (s, 0, 1))
    assert bare == K * p**3 and logarithm == -K * p / 6
    return {"T": str(bare), "integrated_T3": str(logarithm)}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "increment_covariances": network(),
                "signs": signatures(),
                "straight_jets": poles(),
                "parabola": curvature(),
            },
            indent=2,
            sort_keys=True,
        )
    )
