"""Crossed exact gauge tests from conditional two-frame Haar integration."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod
from functools import cache
import json


@cache
def moment(a, b):
    return Fraction(6 * factorial(a) * factorial(b), factorial(a + b + 3))


@cache
def diagonal(d, a, b):
    return sum(
        (-1) ** (i + j) * comb(a, i) * comb(b, j) * moment(d - a + i, d - b + j)
        for i in range(a + 1)
        for j in range(b + 1)
    )


def two_frames(k, l):
    """Coefficients of x^j, integrating over the second line first."""
    coefficients = [Fraction()] * (2 * l + 1)
    count = 0
    for a, b, c, d in product(range(l + 1), repeat=4):
        margins = (a + b, c + d, a + c, b + d)
        if max(margins) > l:
            continue
        count += 1
        total = a + b + c + d
        choices = prod(comb(l, j) * factorial(j) for j in margins)
        divisors = prod(factorial(j) for j in (a, b, c, d))
        weight = Fraction(
            2 * choices * (-1) ** (b + c), divisors * factorial(total + 2)
        )
        weight *= diagonal(k + l, a, d)
        for j in range(total + 1):
            coefficients[2 * l - total + j] += weight * (-1) ** j * comb(total, j)
    while not coefficients[-1]:
        coefficients.pop()
    return coefficients, count


def check(k, l):
    coefficients, count = two_frames(k, l)
    assert sum(coefficients) == moment(k + l, k + l)
    assert sum(
        v * Fraction(6, (j + 1) * (j + 2) * (j + 3)) for j, v in enumerate(coefficients)
    ) == moment(k, k) * moment(l, l)
    assert coefficients == two_frames(l, k)[0]
    # The angular polynomial (x T')' has monomials j^2 x^(j-1).
    integrated = sum(
        v * j * j * Fraction(1, 6 * j) for j, v in enumerate(coefficients) if j
    )
    local = Fraction(k * l, 18) * (
        2 * moment(k + l - 1, k + l) - 4 * moment(k + l, k + l)
    )
    assert integrated == local == Fraction(k * l, 3 * (k + l)) * moment(k + l, k + l)
    if k == l == 1:
        assert [v * 5040 for v in coefficients] == [11, 2, 11]
        assert 3 * integrated == Fraction(1, 420)
    return dict(
        k=k, l=l, contractions=count, T=list(map(str, coefficients)), W=str(integrated)
    )


if __name__ == "__main__":
    rows = [check(k, l) for l in range(1, 9) for k in range(1, l + 1)]
    print(json.dumps(rows, indent=2))
