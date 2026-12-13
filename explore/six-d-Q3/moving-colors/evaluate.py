"""Evaluate every moving-wave graph pair both by expansion and determinants."""

from itertools import permutations
from math import prod
from pathlib import Path
from fractions import Fraction
import json

import sympy as sp


def sign(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


def alternant(waves, powers):
    expanded = sum(
        sign(p) * prod(waves[j] ** powers[i] for i, j in enumerate(p))
        for p in permutations(range(3))
    )
    assert expanded == sp.Matrix([[x**a for a in powers] for x in waves]).det()
    return expanded


def evaluate(rows, parameters):
    values = [Fraction(0) for _ in range(6)]
    for row in rows:
        p = row["powers"]
        weight = alternant(parameters[:3], p[:3]) * alternant(parameters[3:6], p[3:6])
        weight *= parameters[6] ** p[6] * parameters[7] ** p[7]
        for i, x in enumerate(row["weighted"]):
            values[i] += weight * Fraction(x)
    assert sum(values) == 0
    return values


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("axial.json").read_text())
    rows = data["coefficients"]
    matrix = sp.Matrix([[sp.Rational(x) for x in r["weighted"]] for r in rows])
    assert matrix[data["minor_rows"], :5].det() == sp.Rational(
        data["first_five_determinant"]
    )
    assert matrix.nullspace() == [sp.ones(6, 1)]
    X = (1, 2, 3)
    Y = (2, -1, 4)
    matrix = []
    for z in (1, 2, 3, 4, 5):
        p = X + Y + (z, 1)
        values = evaluate(rows, p)
        assert all(values)
        print(p, *values, "sum", sum(values))
        matrix.append(values)
    print("rank on moving waves", sp.Matrix(matrix).rank())
    assert sp.Matrix(matrix).rank() == 5
