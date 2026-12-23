"""Exact quotient tests for the mixed rank-three pencil."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod


def rising(value, n):
    return prod(value + i for i in range(n))


def normalization(j, r):
    return rising(F(3, 2), j) * factorial(r) / rising(F(3, 2), j + r)


def quotient(terms, keep_all=False):
    result = defaultdict(F)
    for (i, j, r), coeff in terms.items():
        if i > r:
            continue
        assert min(i, j, r) >= 0
        factor = prod(F(2 * (r - u), 2 * (j + u) + 3) for u in range(i))
        if keep_all or r - i >= 2:
            result[j + i, r - i] += coeff * factor
    return {indices: value for indices, value in result.items() if value}


def bracket(p, s, j, r):
    # Polynomial potential C=VP+a_z P-WR in z,q,y.
    terms = defaultdict(F)
    for l in range(s + 1):
        terms[p - 2 + l, j + s - l, r - 1 + l] -= p * r * comb(s, l)
    for l in range(s):
        a = s * comb(s - 1, l)
        terms[p - 1 + l, j + s - 1 - l, r + l] += a * (F(2 * j, 3) - r + p)
        terms[p - 2 + l, j + s - l, r - 1 + l] -= a * F(2 * r, 3)
    for l in range(s - 1):
        a_r = s * (s - 1) * comb(s - 2, l)
        terms[p + l, j + s - 2 - l, r + 1 + l] += a_r * (1 - F(p + l, r + 1 + l))
    return quotient(terms)


def check():
    count = 0
    for i, s in product(range(9), range(9)):
        terms = {(i - 1 + l, s + 1 - l, l): comb(s + 1, l) for l in range(1, s + 2)}
        if i:
            terms[i - 1, s + 1, 0] = i
        actual = quotient(terms, keep_all=True)
        if i < 2:
            assert list(actual) == [(s + i, 1 - i)]
            assert next(iter(actual.values())) > 0
        else:
            assert not actual
        count += 1
    print("odd exact rows:", count)

    count = 0
    for p, s, j, r in product(range(2, 9), range(7), range(7), range(2, 13)):
        actual = bracket(p, s, j, r)
        k, u = j + s + p - 2, r + 1 - p
        if u < 2:
            assert not actual
        else:
            factor = -s * (r + 1) - p * (j + r + F(1, 2))
            predicted = factor * normalization(j, r) / normalization(k, u)
            assert actual == {(k, u): predicted}, (p, s, j, r, actual, predicted)
        count += 1
    print("polynomial bracket versus normalized Laurent action:", count)


if __name__ == "__main__":
    check()
