"""Check the downward closed region and all odd insertions at power fourteen."""

from fractions import Fraction
from itertools import product


def keep(m, n):
    return (m <= 12 and n <= 11) or (m <= 14 and n <= 9)


def profiles(m, shift):
    for w in range(m + 4 + shift):
        if (m + w - 1) % 2:
            continue
        n = (m + w - 1) // 2
        if keep(m, n):
            yield n, m + 3 + shift - w, w


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m, n, i, j, l in product(range(16), range(14), range(16), range(14), range(5)):
        if keep(m + i + 3 * l, n + j + l):
            assert keep(m, n) and keep(i, j)
    for m in (7, 12, 13, 14):
        print("power", m, "defect (determinant, vectors, forms)", list(profiles(m, 1)))
    assert [w for n, h, w in profiles(7, 0)] == list(range(0, 11, 2))
    assert [w for n, h, w in profiles(7, 1)] == list(range(0, 11, 2))
    assert [w for n, h, w in profiles(12, 0)] == list(range(1, 12, 2))
    assert [w for n, h, w in profiles(14, 0)] == [1, 3, 5]
    assert {
        (i, j, loops)
        for i, j, loops in product(range(7, 15, 2), range(7, 15, 2), range(0, 5, 2))
        if i + j + 3 * loops <= 14
    } == {(7, 7, 0)}
    unit = -1 / (2 * Fraction(-1, 6) * (-(2**16)) ** 2)
    assert unit == Fraction(3, 2**32)
    for n, h, w in profiles(14, 1):
        pairs = []
        for a, b in product(profiles(7, 0), repeat=2):
            if a[2] + b[2] - 1 != w:
                continue
            assert a[0] + b[0] == n and a[1] + b[1] - 1 == h
            pairs.append((a[2], b[2]))
        assert len(pairs) == (w + 3) // 2
        print("forms", w, "ordered pairs", pairs)
    print("coefficient of the self-bracket times pi^20", unit)

    # A = A_0 + A_2 + ... , QZ = A_0 + d_2 Z.  The integrated
    # bracket is symmetric on these even coefficients.  Record its
    # unordered argument pairs and coefficient after stripping pi^(-20).
    from collections import defaultdict

    A = {(w, "A"): 1 for _, _, w in profiles(7, 0)}
    QZ = {(0, "A"): 1, (2, "d2Z"): 1}
    changed = {x: A.get(x, 0) - QZ.get(x, 0) for x in A.keys() | QZ.keys()}

    def terms(result, first, second, factor):
        for x, y in product(first, second):
            w = x[0] + y[0] - 1
            if 1 <= w <= 5:
                result[w, *sorted((x, y))] += first[x] * second[y] * factor

    old = defaultdict(Fraction)
    terms(old, A, A, unit)
    # Flow integrates -{A-sQZ,Z}. The Q derivative of {X,Z}
    # is -{X,QZ} for X=A,QZ.
    calibration = Fraction(-(2**32), 6)
    terms(old, A, QZ, 1 / calibration)
    terms(old, QZ, QZ, -1 / (2 * calibration))
    direct = defaultdict(Fraction)
    terms(direct, changed, changed, unit)
    assert old == direct
    for w, pairs in [(1, []), (3, [(2, 2)]), (5, [(2, 4), (4, 2)])]:
        assert [
            (x[0], y[0])
            for x, y in product(A, repeat=2)
            if x[0] and y[0] and x[0] + y[0] - 1 == w
        ] == pairs
        surviving = [
            (x, y, str(z)) for (i, x, y), z in sorted(direct.items()) if w == i and z
        ]
        assert len(surviving) == {1: 0, 3: 3, 5: 2}[w]
        print("after flow, forms", w, surviving)
