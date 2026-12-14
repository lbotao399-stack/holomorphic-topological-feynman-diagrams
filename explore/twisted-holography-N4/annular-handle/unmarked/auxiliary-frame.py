"""Frame changes on the full ordered determinant and the polynomial stabilizer."""

from fractions import Fraction
from itertools import permutations
from math import comb
from pathlib import Path
import json
import sys
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "perpendicular"))
from mass_period import det


def derivative(n, d):
    # C diagonal; A,B carry the two possible one-off-diagonal entries.
    # Only the first n rows depend on u. Scale these by d+1.
    I = range(n)
    c = [1 + i + i**2 for i in I]
    upper = [
        [sum(c[i] ** r * c[j] ** (d - r) for r in range(d + 1)) for j in I] for i in I
    ]

    def mass(i, j, u):
        # A_{ij}=B_{ji}=1. Nonzero diagonals test cancellations.
        rows = []
        for a in I:
            rows.append(
                [(d + 1) * int(a == b) for b in I]
                + [u * (d + 1) * c[a] ** d * int(a == b) for b in I]
                + [
                    u * upper[a][b] * (a * a * int(a == b) + int((a, b) == (i, j)))
                    for b in I
                ]
            )
        for a in I:
            rows.append(
                [0] * n
                + [int(a == b) for b in I]
                + [a * a * int(a == b) + int((a, b) == (i, j)) for b in I]
            )
        for a in I:
            rows.append(
                [(a + 1) * int(a == b) + int((a, b) == (j, i)) for b in I]
                + [0] * n
                + [int(a == b) for b in I]
            )
        return Fraction(det(rows), (d + 1) ** n)

    def at_origin(i, j):
        zero = mass(i, j, 0)
        assert zero == 1
        return sum(
            Fraction((-1) ** (u + 1) * comb(n, u), u) * (mass(i, j, u) - zero)
            for u in range(1, n + 1)
        )

    assert at_origin(-1, -1) == 0
    vals = {(i, j): at_origin(i, j) for i, j in permutations(I, 2)}
    pairs = []
    for i, j in permutations(I, 2):
        if i >= j:
            continue
        actual = 2 * (vals[i, j] - vals[j, i]) / (c[i] - c[j])
        assert actual == 2 * sum(c[i] ** r * c[j] ** (d - 1 - r) for r in range(d))
        pairs.append(int(actual))
    return dict(N=n, d=d, pairs=pairs, determinants=(n + 1) * (1 + n * (n - 1)))


def frame(k):
    def e(i, j):
        z = s.zeros(k)
        z[i, j] = 1
        return z

    pairs = list(permutations(range(k), 2))
    diag = [e(i, i) - e(k - 1, k - 1) for i in range(k - 1)]
    basis = diag + [e(i, j) for i, j in pairs]
    tests = diag[:]
    for i, j in pairs:
        L = s.eye(k) + e(i, j)
        Linv = s.eye(k) - e(i, j)
        U = L * e(i, j) * Linv
        V = L * e(j, i) * Linv
        assert U**2 == V**2 == s.zeros(k)
        tests.append(U * V - V * U)

    # trace pairing against each generator, avoiding dense matrix products
    def pair(T):
        return [T[i, i] - T[k - 1, k - 1] for i in range(k - 1)] + [
            T[j, i] for i, j in pairs
        ]

    assert len(basis) == len(tests) == k * k - 1
    S = s.eye(k) + sum((e(i, i + 1) for i in range(k - 1)), s.zeros(k))
    rows = []
    ranks = []
    for A in (s.eye(k), S, S.T):
        Ai = A.inv()
        rows.extend([pair(A * T * Ai) + pair(-T) for T in tests])
        ranks.append(s.Matrix(rows).to_DM().rank())
    assert ranks == [k * k - 1, 2 * k * k - k - 1, 2 * k * k - 2]
    return dict(k=k, tests_per_direction=len(rows), ranks=ranks)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ordered=[derivative(n, d) for n in range(2, 7) for d in range(1, 9)],
                stabilizer=[frame(k) for k in range(2, 9)],
            ),
            indent=2,
        )
    )
