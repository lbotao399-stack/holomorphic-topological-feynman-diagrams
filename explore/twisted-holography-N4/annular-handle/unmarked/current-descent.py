"""Ordered current and tag derivatives compared by complete Wick interpolation."""

from functools import cache
from fractions import Fraction
from math import prod
from itertools import combinations, product
from hashlib import sha256
import json
from pathlib import Path
import sys
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "perpendicular"))
from mass_period import det, extraction
from ghost_period import scale, wedge, plus


def test(n):
    idx = tuple(range(n))
    lam = [i + 2 for i in idx]
    b = [i**2 + 1 for i in idx]
    c = [1 + 2 * i + i**2 for i in idx]
    mu = 7
    f = [x * y + mu for x, y in zip(lam, b)]
    unit = {0: 1}

    @cache
    def edge(i, j):
        return wedge(
            {1 << (2 * i): 1, 1 << (2 * j): -1}, {2 << (2 * i): 1, 2 << (2 * j): -1}
        )

    def raw(arcs, t):
        # C diagonal. A,B are the off-diagonal species in this orientation.
        A = [[int(i == j) * lam[i] for j in idx] for i in idx]
        B = [[int(i == j) * b[i] for j in idx] for i in idx]
        for i, j in arcs:
            B[i][j] = A[j][i] = t
        H = [
            [
                2 * mu * int(i == j)
                + sum(A[i][k] * B[k][j] + B[i][k] * A[k][j] for k in idx)
                for j in idx
            ]
            for i in idx
        ]
        curr = tag = 0
        for i in idx:
            temp = H[i]
            H[i] = [B[i][j] * (c[i] ** 2 + c[j] ** 2) for j in idx]
            curr += det(H)
            H[i] = [B[i][j] * (c[i] ** 2 + c[i] * c[j] + c[j] ** 2) for j in idx]
            tag += det(H)
            H[i] = temp
        return Fraction(curr, 2**n), Fraction(tag, 3 * 2 ** (n - 1))

    def encode(poly):
        pairs = sorted((k, str(v)) for k, v in poly.items())
        return dict(
            count=len(pairs), digest=sha256(json.dumps(pairs).encode()).hexdigest()
        )

    samples = 0
    actual = [{}, {}]
    for r in range(n):
        weights = extraction(n - 1, r)
        for edges in combinations(combinations(idx, 2), r):
            factor = unit
            for i, j in edges:
                factor = scale(wedge(factor, edge(i, j)), Fraction(-2, c[i] - c[j]))
            if not factor:
                continue
            totals = [0, 0]
            for signs in product((-1, 1), repeat=r):
                orientation = [
                    (i, j) if sgn == 1 else (j, i) for (i, j), sgn in zip(edges, signs)
                ]
                for t, w in enumerate(weights):
                    if w:
                        samples += 1
                        for j, z in enumerate(raw(orientation, t)):
                            totals[j] += prod(signs) * w * z
            for j, z in enumerate(totals):
                actual[j] = plus(actual[j], scale(factor, z))
    current = sum(c[i] ** 2 * b[i] * prod(f[j] for j in idx if i != j) for i in idx)
    assert actual[0] == {0: current}
    mismatch = plus(actual[0], scale(actual[1], -1))
    formula = {}
    for i, j, k in combinations(idx, 3):
        cst = (
            Fraction(2, 3)
            * (b[i] + b[j] + b[k])
            * prod(f[l] for l in idx if l not in (i, j, k))
        )
        formula = plus(formula, scale(wedge(edge(i, j), edge(j, k)), cst))
    assert mismatch == formula
    return dict(
        N=n,
        determinants=2 * n * samples,
        bracket=current,
        mismatch=encode(mismatch),
        x1y1x2y2=str(mismatch.get(15, 0)),
    )


def shears():
    x, y, z = s.symbols("x y z")
    orders = []
    for m in range(2, 13):
        # Polarize z x^(m-1) from (x+t z)^m and shift z by x².
        grid = s.Matrix([[i**j for j in range(m + 1)] for i in range(m + 1)])
        coeff = grid.inv().row(1)
        correction = s.expand(
            sum(coeff[i] * (x + i * z) ** m for i in range(m + 1)) / m
        )
        assert correction == z * x ** (m - 1)
        assert s.expand(correction.subs(z, z + x**2) - correction) == x ** (m + 1)
        orders.append(m + 1)
    return orders


if __name__ == "__main__":
    print(
        json.dumps(
            dict(shear_degrees=shears(), full=[test(n) for n in range(1, 6)]), indent=2
        )
    )
