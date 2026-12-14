"""Every monomial moment on one of three cyclically equivalent marked triangles."""

from itertools import combinations
from functools import cache
from math import factorial as fac, comb
from fractions import Fraction as F
from flint import fmpq_poly, fmpq
import json

s = fmpq_poly([0, 1])
r = 1 - s * s


def beta(i, j):
    return fmpq(fac(2 * i) * fac(2 * j), 4 ** (i + j) * fac(i) * fac(j) * fac(i + j))


@cache
def kernel(a, b):
    if b == 1 and not a:
        return 1 - s
    if a:
        return kernel(a - 1, b) - beta(a - 1, b) * r ** (a + b - 1)
    return (-s * s) * kernel(a, b - 1) + beta(a, b - 1) * r ** (a + b - 1)


def moment(row):
    a, b, c, d, e = row
    k = c + d + e
    total = fmpq_poly()
    for i in range(a + 1):
        for j in range(b + 1):
            simplex = fmpq(fac(a - i) * fac(b - j) * fac(k + 1), fac(a + b - i - j + k + 3))
            line = fmpq(fac(d + i) * fac(e + j), fac(d + i + e + j + 1))
            total += (
                comb(a, i)
                * comb(b, j)
                * s ** (2 * (i + j))
                * r ** (a + b - i - j)
                * simplex
                * line
            )
    total *= kernel(c + 1, d + e + 2)
    return -6 * sum(F(str(v)) / (i + 1) for i, v in enumerate(total.coeffs()))


def power(k):
    return sum(moment([k * int(i == j) for i in range(5)]) for j in range(5))


def run():
    a = moment([0] * 5)
    assert a == power(1) == -F(1, 20)
    x, y = power(2), power(4)
    z = sum(
        moment([2 * int(i in pair) for i in range(5)]) for pair in combinations(range(5), 2)
    )
    return dict(zip(("one", "S2", "S4", "S22"), map(str, (a, x, y, z))))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
