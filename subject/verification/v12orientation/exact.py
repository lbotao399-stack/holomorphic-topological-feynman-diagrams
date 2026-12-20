"""Small rational matrix and exterior-order utilities. No project imports."""

from fractions import Fraction as Q
from math import prod


def sign(n):
    return -1 if n % 2 else 1


def order(word, target):
    """Sign of the permutation of distinct one-forms."""
    assert len(set(target)) == len(target) == len(word)
    assert set(word) == set(target)
    indices = {letter: j for j, letter in enumerate(target)}
    positions = [indices[letter] for letter in word]
    return sign(sum(i > j for k, i in enumerate(positions) for j in positions[k + 1 :]))


def det(a):
    """Fraction-free elimination with row pivoting, also for rational input."""
    m = [list(r) for r in a]
    n = len(m)
    assert all(len(r) == n for r in m)
    if not n:
        return Q(1)
    parity, previous = 1, Q(1)
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if m[i][k]), None)
        if pivot is None:
            return Q(0)
        if k != pivot:
            m[k], m[pivot] = m[pivot], m[k]
            parity *= -1
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = Q(m[i][j] * m[k][k] - m[i][k] * m[k][j], previous)
        previous = m[k][k]
    return Q(parity * m[-1][-1])


def factor_order(blocks, sizes):
    return [(name, j) for name in blocks for j in range(sizes[name])]


def block_sign(blocks, target, sizes):
    """Use full one-forms even when some named blocks are empty."""
    return order(factor_order(blocks, sizes), factor_order(target, sizes))


def simplex(powers):
    """Monomial integral with unit total and first coordinate eliminated."""
    from math import factorial

    return Q(
        prod(factorial(k) for k in powers), factorial(sum(powers) + len(powers) - 1)
    )
