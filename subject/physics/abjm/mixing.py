"""Reconstruct the two-loop operator from Bianchi (4.27) and (4.28).

A, B, C are independent formal integral coefficients. No higher-length
matrix or expansion in dimensional regularization is used as input.
"""

from functools import cache
from itertools import combinations
from math import prod

import sympy as sp

s, r, A, B, C = sp.symbols("sigma rho A B C")
delta = s**2 - 2 * r - 2
omega = (r + 1) ** 2 - s**2


def published_three():
    """2608.27701v1 (4.27), rows (3), (2,1), (1,1,1)."""
    g = sp.zeros(3)
    g[0, 0] = (
        -9 * r * delta * (delta + (r + 1) * (r + 5)) * A
        + 18 * r * (2 * (r + 2) * delta + (r + 6) * omega) * B
        - 18 * r * omega * C
    )
    g[0, 1] = -18 * r * s * (r + 2) * delta * A + 36 * r * s * (r - 1) * (r + 2) * B
    g[0, 2] = (
        -18 * r * delta * (delta + 3 * (r + 1)) * A
        + 36 * r * ((r + 2) * delta + 2 * omega) * B
        + 36 * r * omega * C
    )
    g[1, 1] = (
        -6 * r * delta * (2 * delta + (r + 1) * (r + 8)) * A
        + 4 * r * (9 * (r + 2) * delta + 2 * (r + 10) * omega) * B
        + 4 * r * (r + 4) * omega * C
    )
    g[1, 2] = (
        -18 * r * s * (r + 2) * delta * A
        + 12 * r * s * (2 * delta + (r + 4) * (r - 1)) * B
        + 24 * r * s * omega * C
    )
    g[2, 2] = (
        -18 * r * (r + 1) * (r + 2) * delta * A
        + 36 * r * (r + 2) * delta * B
        + 36 * r * (r + 2) * omega * C
    )
    for i, j in combinations(range(3), 2):
        g[j, i] = g[i, j]
    return g


def published_four():
    """The two components printed in (4.28), in their displayed order."""
    return (
        -16 * r * delta * ((5 * r + 16) * delta + (r + 1) * (r**2 + 19 * r + 52)) * A
        + 32
        * r
        * (
            delta**2
            + (7 * r**2 + 21 * r - 19) * delta
            + (r**2 - 1) * (r**2 + 24 * r + 74)
        )
        * B
        - 32
        * r
        * (delta**2 + (2 * r**2 + 10 * r - 3) * delta + (r**2 - 1) * (5 * r + 22))
        * C,
        -96 * r * (r + 1) * (r + 2) * (r + 3) * delta * A
        + 288 * r * (r + 2) * (r + 3) * delta * B
        + 96 * r * (r + 2) * (r + 3) * (2 * omega - delta) * C,
    )


@cache
def partitions(n, largest=None):
    if not n:
        return ((),)
    return tuple(
        (i, *tail)
        for i in range(min(largest or n, n), 0, -1)
        for tail in partitions(n - i, i)
    )


@cache
def coefficient(exponents, parts):
    # Coefficient of a monomial in the alternant times the power sums.
    if not parts:
        assert sorted(exponents) == list(range(len(exponents)))
        return (-1) ** sum(x < y for x, y in combinations(exponents, 2))
    value = 0
    for i, t in enumerate(exponents):
        if t >= parts[0]:
            v = exponents[:i] + (t - parts[0],) + exponents[i + 1 :]
            if len(set(v)) == len(v):
                value += coefficient(v, parts[1:])
    return value


def character(shape, parts):
    return coefficient(
        tuple(t + len(shape) - 1 - i for i, t in enumerate(shape)), parts
    )


def contents(shape):
    return [j - i for i, t in enumerate(shape) for j in range(t)]


def norm(shape, sigma=s, rho=r):
    return prod(rho + sigma * j + j * j for j in contents(shape))


def tree(n):
    p = partitions(n)
    x = sp.Matrix([[character(shape, mu) for shape in p] for mu in p])
    return (x * sp.diag(*(norm(shape) for shape in p)) * x.T).applyfunc(sp.expand)


def reconstruction():
    # Rows act on the first operator of a trace-basis pairing.
    swap = sp.Matrix([[0, 3, 0], [2, 0, 1], [0, 3, 0]])
    cycle = sp.Matrix([[1, 0, 1], [0, 2, 0], [2, 0, 0]])
    pair = sp.Matrix([[0, 3 * s, 3], [0, r + 4, 2 * s], [0, 0, 3 * (r + 2)]])
    g = tree(3)
    raw = published_three()
    # Triangular elimination on G^(2) (G^(0))^(-1).
    action = (raw * g.inv()).applyfunc(sp.cancel)
    three = action[2, 0] / 2
    cap = (action[0, 2] - three) / 3
    transposition = action[1, 0] / 2
    diagonal = action[0, 0] - three
    assert (
        (
            action
            - diagonal * sp.eye(3)
            - three * cycle
            - cap * pair
            - transposition * swap
        )
        .applyfunc(sp.expand)
        .is_zero_matrix
    )
    assert three == 0
    # Last diagonal, n=4. The tree metric of p_(2,1,1) with p_(1,1,1,1)
    # is obtained independently from the character table.
    g4 = tree(4)
    first, last = published_four()
    d4 = sp.cancel(
        (last - 6 * transposition * g4[3, 4] - 4 * (r + 3) * cap * g4[4, 4]) / g4[4, 4]
    )
    quadratic = sp.expand(d4 / 4 - diagonal / 3)
    linear = sp.expand(diagonal / 3 - 2 * quadratic)
    assert sp.expand(linear + delta * A - 2 * r * B + 2 * C) == 0
    assert quadratic == 0
    assert sp.expand(cap + 2 * (B - C)) == 0
    assert sp.expand(transposition - 2 * s * (B - C)) == 0
    # Held-out single trace at n=4. Four adjacent and two opposite swaps.
    held = (
        4 * linear * g4[0, 0]
        + transposition * (4 * g4[1, 0] + 2 * g4[2, 0])
        + cap * (4 * s * g4[1, 0] + 8 * g4[3, 0])
    )
    assert sp.expand(held - first) == 0
    print("source | (4.27) all 6 and (4.28) last diagonal, exact in sigma,rho,A,B,C")
    print("Euler, factorial Euler, transposition, three-cycle, pair")
    for term in [linear, quadratic, transposition, three, cap]:
        print(sp.collect(sp.expand(term), [A, B, C]))
    print("held out | (4.28) first diagonal, residual", sp.expand(held - first))
    # A spurious three-cycle cannot be absorbed by changing the other columns.
    assert cycle[2, 0] and not (swap[2, 0] or pair[2, 0])
    return linear, transposition, cap


if __name__ == "__main__":
    reconstruction()
