"""Planar symmetries, single-mode Jacobiators and the resolved contact operators."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, perm
from pathlib import Path

HERE = Path(__file__).resolve().parent


@cache
def bracket(f, g):
    """Expand the binary operation with every odd coefficient independent."""
    a, b = f
    c, d = g
    terms = []
    for j in range(1, min(a + b, c + d, a + c, b + d) + 1, 2):
        value = sum(
            (-1) ** t
            * comb(j, t)
            * perm(a, j - t)
            * perm(b, t)
            * perm(c, t)
            * perm(d, j - t)
            for t in range(max(0, j - a, j - d), min(j, b, c) + 1)
        )
        if value:
            terms.append((j, (a + c - j, b + d - j), value))
    return tuple(terms)


def jacobi(f, g, h):
    """Return all nested orders, retaining even the constant output for the test."""
    terms = Counter()
    for a, b, c in ((f, g, h), (g, h, f), (h, f, g)):
        for i, mode, v in bracket(a, b):
            for j, result, w in bracket(mode, c):
                terms[min(i, j), max(i, j), result] += v * w
    return {key: v for key, v in terms.items() if v}


def cubic_tests():
    for m in range(3, 27):
        count = 0
        for a in range(m + 9):
            for b in range(12):
                got = jacobi((3, 0), (0, m), (a, b))
                want = {}
                for n in range(5, m + 2, 2):
                    value = 6 * perm(m, n - 1) * perm(a, n - 2) * b * (m - n + b)
                    if not value:
                        continue
                    result = (a - n + 2, m - n + b - 1)
                    want[1, n, result] = -comb(n, 2) * value
                    want[3, n - 2, result] = 3 * value
                assert got == want, (m, a, b, got, want)
                count += 1
        print("fixed pair 3", m, "arbitrary multiplier tests", count)
        bracket.cache_clear()
    test = jacobi((3, 0), (0, 7), (5, 2))
    assert test.pop((1, 5, (2, 3))) + Q(10, 3) * test.pop((3, 3, (2, 3))) == 0
    assert test == {(1, 7, (0, 1)): -304819200, (3, 5, (0, 1)): 43545600}
    print("three polynomial waves", *sorted(test.items()))


def projection(i, j, k, power):
    """Apply the three determinants in x^power y^(i+j-power) z^(i+k-power)."""
    a = i + k
    result = 0
    for ell in range(i + 1):
        # First input w^(a-ell) z^ell, second w^(j+ell) z^(i-ell).
        for t in range(power + 1):
            c = a - ell - power + t
            d = ell - t
            e = j + ell - t
            f = i - ell - power + t
            if min(c, d, e, f) < 0:
                continue
            # Number of w and z derivatives remaining on the last input.
            assert (d + f, c + e) == (i - power, i + j + k - power)
            result += (
                (-1) ** (ell + t + c + f)
                * comb(i, ell)
                * comb(power, t)
                * perm(a - ell, power - t)
                * perm(ell, t)
                * perm(j + ell, t)
                * perm(i - ell, power - t)
                * factorial(c + d)
                * factorial(e + f)
            )
    return result


def factor(i, j, k):
    return (
        (-1) ** k
        * factorial(i)
        * factorial(j)
        * factorial(k)
        * factorial(i + j + k + 1)
        // factorial(j + k + 1)
    )


def projector_tests():
    count = 0
    for n in range(2, 27, 2):
        for i in range(n + 1):
            for j in range(n - i + 1):
                k = n - i - j
                for r in range(min(i + j, i + k) + 1):
                    got = projection(i, j, k, r)
                    assert got == (factor(i, j, k) if i == r else 0)
                    count += 1
    print("determinant contractions", count)


def data(name):
    return (HERE / name).read_text().splitlines()


def atan(d, n):
    return sum(Q((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n))


def physics():
    # Independent sources for the lower terms and two Wilson multipliers.
    rows = [line.split() for line in data("reduced.log")[-7:]]
    assert [int(x[0]) for x in rows] == list(range(3, 10))
    b = {int(k): Q(v) for k, _, v in rows}
    for k, soft, _ in rows:
        n = 2 * int(k) + 1
        assert Q(soft) == 6 * b.get(int(k) - 1, 0) - n * (n - 1) * b[int(k)]
    first = -3 * 6 * factorial(7) * b[3]
    assert first == Q(31008, 715)
    assert first / 14155776 == Q(323, 105431040)
    print("w^3, z^6 differential", first, "calibrated", first / 14155776)
    print("w^3, z^7, w^5z^2 label", -304819200 * b[3])
    line = {}
    for row in data("line_six.log"):
        if row.startswith("quartic recurrence"):
            break
        if row.startswith("coefficient "):
            _, degree, i, j, _, _, value = row.split()
            line[int(degree), int(i), int(j)] = Q(value)
    r = line[9, 1, 2] / line[7, 0, 2]
    assert b[4] / b[3] == Q(6200209, 21909090) != r == Q(61, 210)
    print("nonzero d ratio", b[4] / b[3], r)
    a, c = map(
        Q, next(t for t in data("soft_distinct.log") if t.startswith("u6 ")).split()[1:]
    )
    rho = line[13, 0, 4] / line[7, 0, 2] ** 2
    assert c and rho == Q(1428253, 81756675)
    print(
        "zero d ratio, bulk rational and pi^2",
        a / b[3] ** 2,
        c / b[3] ** 2,
        "line",
        rho,
    )
    pi0 = 16 * atan(5, 24) - 4 * atan(239, 9)
    pi1 = 16 * atan(5, 25) - 4 * atan(239, 10)
    lower, upper = a + c * pi1**2, a + c * pi0**2
    soft6 = next(row for row in data("projections.log") if row.startswith("soft 6 "))
    _, _, theta, tree = soft6.split()
    assert int(tree) == 156
    marked = Q(theta) / 156
    t = b[5] / 26 - b[6]
    assert t == Q(75342974677, 158275188684112500)
    assert marked == Q(1875129833153, 1645998260226445125000)
    assert 0 < marked < lower < upper
    assert 177 < t / upper < t / lower < 178
    assert 417 < t / marked < 418
    print("d^3 V and V^2 graph inputs", t, marked)
    print("binary zero", 177, 178, "two-loop zero", t / marked, 417, 418)
    print("bare four-loop is nonzero, soft coefficient negative")
    for i, j, v in [
        (7, 5, -21 * b[3] ** 2),
        (7, 11, -78 * b[3]),
        (13, 5, -21 * b[3]),
        (13, 11, -78),
    ]:
        k = 2
        print(
            "contact",
            i,
            j,
            k,
            "derivative",
            j + k,
            "integer factor",
            factor(i, j, k),
            "coefficient without u6 powers",
            factor(i, j, k) * v,
        )
    assert factor(7, 11, 2) * (-78 * b[3]) == 8792473830948864000
    assert factor(7, 5, 2) * factor(13, 11, 2) == factor(7, 11, 2) * factor(
        13, 5, 2
    ) * Q(factorial(15) * factorial(27), factorial(21) ** 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cubic_tests()
    projector_tests()
    physics()
