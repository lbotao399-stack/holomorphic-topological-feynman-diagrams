"""Exact checks on the sixth determinant equation and its Cartan tests."""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial

import sympy as sp


def rotations():
    roots = []
    for i in range(0, 8, 2):
        for sign in (-1, 1):
            v = [0] * 8
            v[i : i + 2] = 1, sign
            roots.append(v)
    assert sp.Matrix(roots) * sp.Matrix(roots).T == 2 * sp.eye(8)

    def generator(i, j):
        a = sp.zeros(3)
        a[i, j] = 1
        a[j, i] = -1
        return a

    e = [generator(i, (i + 1) % 3) for i in range(3)]
    for i in range(3):
        x, y, z = e[i], e[(i + 1) % 3], e[(i + 2) % 3]
        assert x * y - y * x == -z
    assert sp.trace(e[0] * e[0]) == -2
    assert sp.trace(e[0] * e[1] * e[2]) == 1
    print("orthogonal roots", len(roots), "cyclic brackets", [-1] * 3)


def darboux():
    u = sp.symbols("u:3")
    p = [sp.Matrix(sp.symbols(f"p{i}_:4")) for i in range(3)]
    j = sp.Matrix([[0, 1], [-1, 0]])
    j = sp.diag(j, j)

    def area(x, y):
        return (x.T * j * y)[0]

    def c(p, u):
        return sum(u[i] * area(p[(i + 1) % 3], p[(i + 2) % 3]) for i in range(3))

    base = c(p, u)
    for perm in permutations(range(3)):
        val = c([p[i] for i in perm], [u[i] for i in perm])
        inv = sum(i > k for i, k in combinations(perm, 2))
        assert sp.expand(val - (-1) ** inv * base) == 0
    shift = sp.Matrix(sp.symbols("a:4"))
    assert sp.expand(c([x + t * shift for x, t in zip(p, u)], u) - base) == 0
    assert (
        sp.expand(
            area(u[0] * p[1] - u[1] * p[0], u[0] * p[2] - u[2] * p[0]) - u[0] * base
        )
        == 0
    )
    assert sp.gcd_list(sp.Poly(base, *(q for a in p for q in a)).coeffs()) == 1
    assert [b for b in range(19) if 12 + 18 - b - 4 * b == 0] == [6]
    print(
        "degree 18 at fixed form, horizontal 12, vertical 6, primitive alternating cubic"
    )


def first_relation():
    # Singlet count from SO(3) spin addition versus the middle weight difference.
    spins = Counter({0: 1})
    weights = Counter({0: 1})
    for _ in range(17):
        new = Counter()
        for j, n in spins.items():
            for k in range(abs(j - 1), j + 2):
                new[k] += n
        spins = new
        new = Counter()
        for j, k in product(weights, (-1, 0, 1)):
            new[j + k] += weights[j]
        weights = new
        assert weights[0] - weights[1] == spins[0]
    n = comb(17, 3) * factorial(14) // (2**7 * factorial(7))
    print("triangle and doubled edges", n, "dimension of lost skew summand", spins[0])
    assert 0 < spins[0] < n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    rotations()
    darboux()
    first_relation()
