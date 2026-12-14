"""Full determinants of the two determinant-one pencils and all-order checks."""

import json
from functools import cache
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
import sympy as s

from mass_period import det, extraction
from ghost_period import plus, wedge, scale


def raw(n, lam, arcs, t):
    # Integer input, entire kN by kN determinant. Auxiliary row 2 for k=3
    # is doubled to clear the symmetrization denominator.
    idx = range(n)
    diag = lambda x: [[x[i] if i == j else 0 for j in idx] for i in idx]
    E, A, B, C, O = [
        diag(d)
        for d in (
            [1] * n,
            lam,
            [i**2 + 2 for i in idx],
            [7 - i**3 for i in idx],
            [0] * n,
        )
    ]
    for i, j in arcs:
        C[i][j] = B[j][i] = t
    mult = lambda a, r: [[r * x for x in row] for row in a]
    anti = [[(lam[i] + lam[j]) * B[i][j] for j in idx] for i in idx]

    def block(rows):
        return det([sum([m[i] for m in row], []) for row in rows for i in idx])

    u = block(((E, C, O), (anti, mult(E, 2), mult(A, 2)), (B, O, E)))
    v = block(((E, A, B, O), (O, E, O, B), (O, O, E, mult(A, -1)), (C, O, O, E)))
    return Fraction(u, 2**n), v


def coefficient(n, r):
    return Fraction(2 * n, 2 * n - r) * comb(2 * n - r, r)


def test(n):
    colors = range(n)
    edges = list(combinations(colors, 2))
    lam = [i * (i + 5) + 1 for i in colors]

    @cache
    def ghost(i, j):
        return wedge(
            {1 << (2 * i): 1, 1 << (2 * j): -1}, {2 << (2 * i): 1, 2 << (2 * j): -1}
        )

    actual = [{}, {}]
    count = 0
    trees = 0
    for m in range(n):
        interp = extraction(3 * n // 2, m)
        for subset in combinations(edges, m):
            q = {0: 1}
            for i, j in subset:
                q = scale(wedge(q, ghost(i, j)), Fraction(-2, lam[i] - lam[j]))
            if not q:
                continue
            trees += 1
            signed = [0, 0]
            for reverse in product((1, -1), repeat=m):
                arcs = [
                    (i, j) if b == 1 else (j, i) for (i, j), b in zip(subset, reverse)
                ]
                for t, h in enumerate(interp):
                    if not h:
                        continue
                    count += 1
                    for k, value in enumerate(raw(n, lam, arcs, t)):
                        signed[k] += prod(reverse) * h * value
            for k, c in enumerate(signed):
                actual[k] = plus(actual[k], scale(q, c))
    omega = scale(plus(*(ghost(i, j) for i, j in edges)), Fraction(1, n))
    outputs = []
    for k, row in enumerate(actual):
        target = {}
        power = {0: 1}
        for r in range(n):
            target = plus(target, scale(power, coefficient(n, r) * (1 + k) ** r))
            power = wedge(power, omega)
        assert not power
        assert target == row, (n, k, plus(row, scale(target, -1)))
        ordered = sorted((i, str(v)) for i, v in row.items())
        outputs.append(
            dict(
                k=k + 3,
                terms=len(row),
                paired=[str(row[(1 << (2 * r)) - 1]) for r in range(n)],
                digest=sha256(json.dumps(ordered).encode()).hexdigest(),
            )
        )
    return dict(N=n, forests=trees, evaluations=count, checks=outputs)


def counts():
    # Direct ordered allocations of r paired labels to j roots, before
    # assigning the relative positions inside each path.
    @cache
    def paths(r, j):
        if j == 0:
            return int(r == 0)
        return sum((l + 1) * paths(r - l, j - 1) for l in range(r + 1))

    for n in range(1, 81):
        for r in range(n):
            assert paths(r, n - r) == coefficient(n, r) * Fraction(n - r, n)
    return sum(range(1, 81))


if __name__ == "__main__":
    a, b, c, d, e, f, x = s.symbols("a b c d e f x")
    X = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    Y = s.Matrix([[a, b, c], [d, e, f], [0, -d, -a - e]])
    assert s.expand(s.trace(X * Y**2)) == 2 * a * d + e * d
    assert s.expand((Y + x * X**2).det()).coeff(x) == -d * d
    U = s.Matrix([[1, c, 0], [a * b, 1, a], [b, 0, 1]])
    V = s.Matrix([[1, a, b, 0], [0, 1, 0, b], [0, 0, 1, -a], [c, 0, 0, 1]])
    assert s.expand(U.det()) == s.expand(V.det()) == 1
    print(
        json.dumps(
            dict(counts=counts(), checks=[test(n) for n in range(1, 5)]), indent=2
        )
    )
