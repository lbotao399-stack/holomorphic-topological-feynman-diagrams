"""Mass-deformed scalar solutions and their linearized F equations."""

from collections import Counter
from fractions import Fraction
from itertools import product

from sympy import Matrix, eye, linear_eq_to_matrix, simplify, sqrt, symbols, zeros


def rectangles(j, transpose):
    a, b = zeros(j, j + 1), zeros(j, j + 1)
    for i in range(j):
        a[i, i] = sqrt(j - i)
        b[i, i + 1] = sqrt(i + 1)
    if transpose:
        a, b = a.T, b.T
    r, n = a.shape
    assert a * a.T + b * b.T == n * eye(r)
    assert a.T * a + b.T * b == r * eye(n)
    return a, b


def tangent(a, b):
    r, n = a.shape
    # Open orbit of the two occupied arrows.
    entries = symbols(f"u:{r * r + n * n}")
    u, v = Matrix(r, r, entries[: r * r]), Matrix(n, n, entries[r * r :])
    derivative = list(u * a - a * v) + list(u * b - b * v)
    assert linear_eq_to_matrix(derivative, entries)[0].rank() == 2 * r * n
    # Each reverse arrow gives this same conifold equation.
    entries = symbols(f"w:{r * n}")
    w = Matrix(n, r, entries)
    assert linear_eq_to_matrix(list(a * w * b - b * w * a), entries)[0].rank() == r * n


def check_blocks():
    tests = Counter()
    for j, trans in product(range(1, 13), [False, True]):
        a, b = rectangles(j, trans)
        if j <= 5:
            tangent(a, b)
        r, n = a.shape
        for k, h in product(range(1, 13), range(9)):
            level = (k + h) * r - k * n
            if not level:
                assert not trans and j * h == k and k * n
                tests["excluded"] += 1
                continue
            magnitude = Fraction(k * (k + h), abs(level))
            sign = 1 if level < 0 else -1
            sigma1 = sign * n * magnitude / (k + h)
            sigma2 = sign * r * magnitude / k
            assert sigma1 == -Fraction(k * n, level)
            assert sigma1 - sigma2 == 1
            # Eq. (4.35), dividing by the common nonzero scale.
            assert magnitude / k * (r - Fraction(k, k + h) * n) + sign == 0
            assert magnitude / k * (r - Fraction(k, k + h) * n) - sign != 0
            tests["W tall" if trans else ("Z wide" if sign > 0 else "W wide")] += 1
    print("Two Gram matrices through j=12, orbit and reverse-arrow ranks through j=5")
    for case, total in sorted(tests.items()):
        print(case, total)


def mobile():
    w, z, y = symbols("w z y")
    # Chart W_1 != 0. Entries are complex coordinates before moment reduction.
    W, Z = Matrix([1, w]), Matrix([z, y])
    assert (Z.T * W)[0] == z + w * y
    assert (Z.T * W)[0].subs(z, -w * y) == 0
    assert simplify((w * Z).subs(z, -w * y)[0] + w**2 * y) == 0
    # Positive scale squared for the mixed D term.
    a, b, c = symbols("a b c", positive=True)
    scale = (c + sqrt(c**2 + 4 * a * b)) / (2 * a)
    assert simplify(a * scale - b / scale - c) == 0
    assert simplify(scale.subs(b, 0) - c / a) == 0
    assert simplify(a * (c / 2 / a) - b / (c / 2 / a) - c) != 0
    print("Mobile branch: cotangent transition and mixed moment map passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check_blocks()
    mobile()
