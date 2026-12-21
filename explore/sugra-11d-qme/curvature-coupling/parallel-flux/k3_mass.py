"""K3 metric kinetic terms, moduli Hessian, flux Chern-Simons checks."""

from itertools import product
from math import comb, factorial

import sympy as s


def frame(i, chirality):
    j, k = 1 + i % 3, 1 + (i + 1) % 3
    form = s.zeros(4)
    form[0, i] = 1
    form[j, k] = chirality
    return form - form.T


def metric():
    plus = [frame(i, 1) for i in range(1, 4)]
    minus = [frame(i, -1) for i in range(1, 4)]
    variations = []
    for i, J in enumerate(plus):
        for B in minus:
            h = -J * B
            assert h == h.T and h.trace() == 0
            for j, K in enumerate(plus):
                assert h * K + K * h == 2 * int(i == j) * B
            variations.append(h)
    assert s.Matrix(
        9, 9, lambda i, j: (variations[i] * variations[j]).trace() / 4
    ) == s.eye(9)
    print("TT frame: 27 Hodge actions, 81 kinetic coefficients")
    # d* for a tracefree variation sends J to 2B.
    # On two surfaces this gives the changes in the four-form star,
    # with amplitudes divided by 2*sqrt(q). Rows label ordered pairs.
    cols = []
    for side, i, j in product(range(2), range(3), range(19)):
        if i == 0:
            cols.append({})
            continue
        key = (3 + j, i) if side == 0 else (i, 3 + j)
        cols.append({key: 1})
    cols.extend([{}, {}])
    gram = s.Matrix(
        len(cols),
        len(cols),
        lambda k, l: sum(value * cols[l].get(key, 0) for key, value in cols[k].items()),
    )
    assert gram == gram.T and gram * gram == gram
    assert gram.trace() == 76 and len(cols) == 116
    print(
        "geometric mass matrix, eigenvalues in flux units",
        1,
        "x",
        gram.trace(),
        0,
        "x",
        len(cols) - gram.trace(),
    )
    z = s.Symbol("z", real=True)
    change = s.cosh(z) ** 2 + s.sinh(z) ** 2 - 1
    assert change.diff(z, 2).subs(z, 0) / 2 == 2
    print("one boost: second derivative of half the squared norm in units q", 2)


def topological():
    # Maxwell variation from 1/2 G^2, second variation of 1/6 G^3,
    # and unit filling difference with three different classes.
    ratio = s.Rational(comb(2, 1), 2)
    assert ratio == s.Rational(comb(3, 1) * 2, 6) == s.Rational(factorial(3), 6) == 1
    patch = s.Rational(2 * 2, 6)
    assert patch == s.Rational(2, 3)
    print("Maxwell, filling, unit linking", ratio, "patch coefficient", patch)
    # Two primitive periods in orthogonal hyperbolic planes on each K3.
    H = s.diag(*[s.Matrix([[0, 1], [1, 0]])] * 2)
    period = [s.Matrix([[1, 0], [h, 0], [0, 1], [0, h]]) for h in (3, 2)]
    first, second = period
    assert (first.T * H * first) * (second.T * H * second) == 24 * s.eye(2)
    dual = s.Matrix([0, 1, 0, 0])
    pair = (dual.T * H * first * second.T * H * dual)[0]
    assert pair == 1
    print(
        "flux (6I,4I): period",
        pair,
        "filling difference in units -2 pi",
        ratio * pair,
        "local prescription",
        patch * pair,
    )
    # Absolute normalization in product metric units before any 3D Weyl scaling.
    ell, V1, V2, q = s.symbols("ell V_1 V_2 q", positive=True)
    gravitational = (2 * s.pi) ** 8 * ell**9
    tension = 1 / ((2 * s.pi) ** 2 * ell**3)
    vector = (gravitational * tension**2 / (2 * s.pi)) ** 2 * q / (V1 * V2)
    scalar = (2 * s.pi / tension) ** 2 * q / (V1 * V2)
    assert s.simplify(scalar - vector) == 0
    assert (
        s.simplify(scalar - 4 * 6 * (2 * s.pi * ell) ** 6 / (V1 * V2)).subs(q, 24) == 0
    )
    print("squared masses", vector, "patch value divided by scalar value", patch**2)


if __name__ == "__main__":
    metric()
    topological()
