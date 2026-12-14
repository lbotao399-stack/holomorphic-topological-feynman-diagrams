"""Pair tests on arbitrary ordered tags and full exterior checks on shears."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import factorial, lcm, prod

import sympy as s
from ghost_period import plus, scale, wedge
from mass_period import det, extraction

x, y, z, t = s.symbols("x y z t")
variables = (x, y, z)


def pair(P, start, end):
    # Two colors. Compute the full noncommutative pencil by polarized matrix words.
    k = P.rows
    line = {v: (1 - t) * u + t * w for v, u, w in zip(variables, start, end)}
    a, b = (P.subs(dict(zip(variables, pt))) for pt in (end, start))
    J = [
        P.diff(v).subs(line).applyfunc(lambda w: s.integrate(w, (t, 0, 1)))
        for v in variables
    ]
    L = a.adjugate()
    R = b.adjugate()
    theta = s.trace(L * J[1] * R * J[2] - L * J[2] * R * J[1])
    rho = -2 * theta / (end[0] - start[0])
    if k == 2:
        assert rho == -2 * s.Matrix([list(b)] + [list(u) for u in J]).det()
    polynomial = [s.Poly(f, *variables) for f in P]
    degree = max(f.total_degree() for f in polynomial)
    coeff = extraction(degree * k, 1)
    total = 0
    for sign in (-1, 1):
        for num, alpha in enumerate(coeff):
            if not alpha:
                continue
            mats = [s.diag(i, j) for i, j in zip(end, start)]
            mats[2][0, 1] = num if sign == 1 else 0
            mats[1][1, 0] = mats[2][0, 1]
            mats[1][0, 1] = mats[2][1, 0] = num if sign < 0 else 0

            @cache
            def sym(exps):
                n = sum(exps)
                if n == 0:
                    return s.eye(2)
                return (
                    sum(
                        (
                            power
                            * mats[i]
                            * sym(exps[:i] + (power - 1,) + exps[i + 1 :])
                            for i, power in enumerate(exps)
                            if power
                        ),
                        s.zeros(2),
                    )
                    / n
                )

            blocks = [
                sum((c * sym(e) for e, c in f.terms()), s.zeros(2)) for f in polynomial
            ]
            M = s.Matrix.vstack(
                *(s.Matrix.hstack(*blocks[i : i + k]) for i in range(0, k * k, k))
            )
            total += sign * alpha * M.det()
    actual = -2 * total / (end[0] - start[0])
    assert actual == rho
    return dict(size=k, degree=int(degree), rho=str(rho))


def matmul(a, b):
    return [[sum(u * v for u, v in zip(row, col)) for col in zip(*b)] for row in a]


def shears(n, polynomial):
    degree = len(polynomial) - 1
    denom = lcm(*range(1, degree + 2))
    I = tuple(range(n))
    lam = [2 + i**2 for i in I]
    c = [1 + 3 * i + i * i for i in I]

    def raw(arcs, u):
        # Integer blocks of the full ordered mass, with every lower row
        # multiplied by denom. No use of the connected block formula.
        B = [[int(i == j) * (2 - i**3) for j in I] for i in I]
        C = [[int(i == j) * c[i] for j in I] for i in I]
        for i, j in arcs:
            C[i][j] = B[j][i] = u
        identity = [[int(i == j) for j in I] for i in I]
        A = [[identity[i][j] * lam[i] for j in I] for i in I]
        powers = [identity]
        for _ in range(degree):
            powers.append(matmul(powers[-1], C))
        bottomL = [
            [
                denom
                * (
                    B[i][j]
                    + sum(coeff * powers[h][i][j] for h, coeff in enumerate(polynomial))
                )
                for j in I
            ]
            for i in I
        ]
        bottomR = [
            [
                denom * identity[i][j] + (denom // 2) * (lam[i] + lam[j]) * B[i][j]
                for j in I
            ]
            for i in I
        ]
        for d, coeff in enumerate(polynomial):
            if coeff:
                w = coeff * (denom // (d + 1))
                for a in range(d + 1):
                    add = matmul(matmul(powers[a], A), powers[d - a])
                    for i, j in product(I, repeat=2):
                        bottomR[i][j] += w * add[i][j]
        return Fraction(
            det([identity[i] + A[i] for i in I] + [bottomL[i] + bottomR[i] for i in I]),
            denom**n,
        )

    def diff(i, j, k):
        return {1 << (2 * i + k): 1, 1 << (2 * j + k): -1}

    def edge(i, j):
        return wedge(diff(i, j, 0), diff(i, j, 1))

    unit = {0: 1}
    actual = {}
    samples = 0
    for r in range(n):
        linear = extraction(n * degree // 2, r)
        for arcs in combinations(combinations(I, 2), r):
            weight = unit
            for i, j in arcs:
                weight = scale(wedge(weight, edge(i, j)), Fraction(-2, lam[i] - lam[j]))
            if not weight:
                continue
            signed = 0
            for signs in product((1, -1), repeat=r):
                oriented = [
                    (i, j) if sign == 1 else (j, i) for (i, j), sign in zip(arcs, signs)
                ]
                for u, w in enumerate(linear):
                    if w:
                        signed += prod(signs) * w * raw(oriented, u)
                        samples += 1
            actual = plus(actual, scale(weight, signed))

    def tree(S):
        size = len(S)
        r = size - 1
        total = 0
        for d in range(size, degree + 1):
            for v in product(range(d - r + 1), repeat=size):
                if sum(v) != d - r:
                    continue
                a = sum(
                    (v[u] - v[w]) * (lam[S[u]] - lam[S[w]])
                    for u, w in combinations(range(size), 2)
                )
                total += Fraction(polynomial[d] * a, d + 1) * prod(
                    c[i] ** e for e, i in zip(v, S)
                )
        star = unit
        for j in S[1:]:
            star = wedge(star, edge(S[0], j))
        return scale(star, total * (-1) ** r * factorial(r))

    @cache
    def blocks(S):
        if not S:
            return unit
        acc = blocks(S[1:])
        for m in range(1, len(S)):
            for subset in combinations(S[1:], m):
                rest = tuple(i for i in S[1:] if i not in subset)
                acc = plus(acc, wedge(tree((S[0],) + subset), blocks(rest)))
        return acc

    assert actual == blocks(I), (n, polynomial, plus(actual, scale(blocks(I), -1)))
    records = sorted((i, str(coefficient)) for i, coefficient in actual.items())
    orders = sorted(set(i.bit_count() // 2 for i in actual))
    assert orders == list(range(n - (n + degree - 1) // degree + 1))
    return dict(
        N=n,
        polynomial=polynomial,
        terms=len(records),
        orders=orders,
        samples=samples,
        digest=sha256(json.dumps(records).encode()).hexdigest(),
    )


if __name__ == "__main__":
    g = x + x * y + x * x * z
    examples = [
        pair(s.Matrix([[1, g], [g**2, 1 + g**3]]), (0, 0, 0), (1, 0, 0)),
        pair(
            s.Matrix([[1, x], [y + z * z, 1 + x * (y + z * z)]]), (0, 0, 0), (1, 0, 1)
        ),
    ]
    assert [u["rho"] for u in examples] == ["-1/180", "-1/3"]
    for k in range(1, 5):
        P = s.Matrix(
            k,
            k,
            lambda i, j: (2 + i * j) * x**2
            + (i + j + 1) * y * z
            - (i - 2 * j) * z**3
            + (i - j) ** 3 * y
            + int(i == j) * z,
        )
        examples.append(pair(P, (1, -1, 4), (3, 2, 1)))
    cases = [
        shears(n, p)
        for n in range(1, 5)
        for p in ([0, 0, 1], [1, 2, 3, 4], [0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 1])
    ]
    print(json.dumps(dict(pairs=examples, shears=cases), indent=2))
