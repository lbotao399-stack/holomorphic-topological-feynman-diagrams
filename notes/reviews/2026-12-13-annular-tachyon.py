"""Polarization without a contraction, and two closed-form block controls."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod
import importlib.util
from pathlib import Path
import json

base = (
    Path(__file__).resolve().parents[2]
    / "explore/twisted-holography-N4/annular-handle/perpendicular"
)
spec = importlib.util.spec_from_file_location("point_tachyon", base / "tachyon.py")
point = importlib.util.module_from_spec(spec)
spec.loader.exec_module(point)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def linear(*terms):
    n = len(terms[0][1])
    return tuple(
        tuple(sum(v * a[i][j] for v, a in terms) for j in range(n)) for i in range(n)
    )


def times(a, b):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a
    )


def principal_pivots(matrix):
    a = [list(row) for row in matrix]
    pivots = [1]
    for i in range(len(a)):
        pivot = a[i][i]
        assert pivot
        for j, k in product(range(i + 1, len(a)), repeat=2):
            a[j][k], remainder = divmod(a[j][k] * pivot - a[j][i] * a[i][k], pivots[-1])
            assert remainder == 0
        pivots.append(pivot)
    return pivots[1:]


def control():
    # Resolvent (I-sE-tF)/(1-st): Y_11=I/2, Y_21=-E/3.
    E = ((0, 1), (0, 0))
    F = ((0, 0), (1, 0))
    I = eye(2)

    def block(ordered):
        rows = [
            (((2, 1), (-1, 3)), I),
            (((1, 2), (1, 0)), linear((-1, E))),
            (((1, 0), (1, 1)), linear((-1, F))),
            (
                ((2, -1), (0, 3)),
                times(E, F) if ordered else linear((Fraction(1, 2), I)),
            ),
            (((0, 1), (1, 2)), linear((0 if ordered else Fraction(-1, 3), E))),
        ]
        return [
            [
                sum(m[j // 2][i // 2] * Y[i % 2][j % 2] for m, Y in rows)
                for j in range(4)
            ]
            for i in range(4)
        ]

    M = block(False)
    assert all((6 * v) % 1 == 0 for row in M for v in row)
    values = principal_pivots([[int(6 * v) for v in row] for row in M])
    other = principal_pivots(block(True))
    receipt = json.loads((base / "tachyon.json").read_text())["noncommuting"]
    assert [[str(y) for y in r] for r in M] == receipt["mass"]
    assert str(Fraction(values[-1], 6**4)) == receipt["determinant"]
    assert str(other[-1]) == receipt["ordered_control"]
    return dict(scaled_by_six=values, fixed_word=other)


def polarize(d):
    G = (
        ((2, 1, -3), (1, -2, 0), (4, -1, 0)),
        ((1, 2, 1), (3, 2, -1), (-3, -2, -3)),
        ((-1, 2, 1), (-2, 0, -3), (2, 1, 1)),
    )
    coeffs = {}
    words = 0
    for b in range(d + 1):
        for c in range(d + 1 - b):
            a = (d - b - c, b, c)
            data = point.transfer(a)
            words += len(data)
            multiplier = factorial(d) // prod(factorial(i) for i in a)
            summands = []
            for w, v in data.items():
                matrix = eye(3)
                for i in w:
                    matrix = times(matrix, G[i])
                summands.append((v * multiplier, matrix))
            coeffs[b, c] = linear(*summands)
    for x, y in coeffs:
        target = eye(3)
        g = linear((-1, G[0]), (-x, G[1]), (-y, G[2]))
        for _ in range(d):
            target = times(target, g)
        value = linear(*((x**i * y**j, m) for (i, j), m in coeffs.items()))
        assert target == value
    assert len(coeffs) == comb(d + 2, 2) and words == 3**d
    return dict(
        degree=d, points=len(coeffs), words=words, matrix_entries=9 * len(coeffs)
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(block=control(), polarization=[polarize(d) for d in range(9)]),
            indent=2,
            sort_keys=True,
        )
    )
