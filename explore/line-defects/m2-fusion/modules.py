"""All matrix-unit relations on signed occupation spaces and independent jet tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

import sympy as sp


def occupations(k, total):
    if k == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in occupations(k - 1, total - first):
                yield (first, *rest)


def action(state, i, j, sector=0, exterior=False):
    """Left differentiation followed by creation. First sector slots have negative exponents."""
    coeff = state[j]
    if i == j or not coeff:
        return coeff, state
    result = list(state)
    if exterior:
        if result[i]:
            return 0, state
        coeff *= (-1) ** sum(state[min(i, j) + 1 : max(i, j)])
    if i < sector and state[i] == -1:
        return 0, state
    result[j] -= 1
    result[i] += 1
    return coeff, tuple(result)


def matrices(state, first, second, beta, sector=0, exterior=False, dual=False):
    k = len(state)
    third = -k * first - second
    indices = range(k)
    pairs = list(product(indices, repeat=2))

    def single(v, i, j):
        if dual:
            coeff, target = action(v, j, i)
            return -coeff - int(i == j) * F(first, beta), target
        return action(v, i, j, sector, exterior)

    # All terms of a given relation carry the same target weight.
    linear = {pair: single(state, *pair)[0] for pair in pairs}
    quadratic = {}
    for i, j, l, h in product(indices, repeat=4):
        c, v = single(state, l, h)
        d, w = single(v, i, j)
        if c * d:
            assert all(
                w[r]
                == state[r]
                + (-1 if dual else 1) * ((i == r) - (j == r) + (l == r) - (h == r))
                for r in indices
            )
        quadratic[i, j, l, h] = c * d
    mm = {(i, j): sum(quadratic[i, r, r, j] for r in indices) for i, j in pairs}
    assert beta * sum(linear[i, i] for i in indices) == second
    casimir = sum(mm[i, i] for i in indices)
    # A4 with denominators cleared.
    assert (
        beta**3
        == beta * (first**2 - second * third)
        - first * beta**2 * casimir
        - first**2 * second
    )
    active = 0
    for i, j, l, h in product(indices, repeat=4):
        xy = quadratic[i, j, l, h]
        yx = quadratic[l, h, i, j]
        xy0 = (j == l) * linear[i, h]
        yx0 = (h == i) * linear[l, j]
        assert xy - yx == xy0 - yx0
        # A3 at n=1 in the ordered, unsymmetrized presentation of GRZ.
        rhs = -third * (xy0 + yx0) - 2 * first * (l == h) * linear[i, j]
        rhs += first * ((j == l) * mm[i, h] - (h == i) * mm[l, j])
        rhs += 2 * first * (quadratic[i, h, l, j] - (j == l) * mm[i, h])
        assert rhs == beta * (xy + yx)
        active += bool(rhs)
    return Counter(states=1, A3=k**4, active=active, A4=1)


def check_colours():
    for k in range(2, 6):
        checks = Counter()
        for v in occupations(k, 1):
            for first, second in [(2, 3), (1, -k), (3, 0), (2, -k)]:
                third = -k * first - second
                if second:
                    checks += matrices(v, first, second, second)
                if third:
                    checks += matrices(v, first, second, third, dual=True)
        for j in range(1, k + 1):
            for occ in combinations(range(k), j):
                checks += matrices(
                    tuple(int(s in occ) for s in range(k)), 3, -3 * j, -3, exterior=True
                )
        for m in (2, 3):
            for v in occupations(k, m):
                checks += matrices(v, 2, 2 * m, 2)
        # Highest and lowered Laurent monomials at every cut, including the two ends.
        for d, i in product([F(2, 3), F(0), F(-k), F(-1)], range(k)):
            sector = i + int(d.denominator == 1 and d + i < 0)
            v = (-1,) * i + (d + i,) + (0,) * (k - i - 1)
            states = {v}
            for r, s in combinations(range(k), 2):
                assert action(v, r, s, sector)[0] == 0
                coeff, w = action(v, s, r, sector)
                if coeff:
                    inv, target = action(w, r, s, sector)
                    assert inv and target == v
                    states.add(w)
            for w in sorted(states):
                checks += matrices(w, 3, 3 * d, 3, sector)
        print("K", k, dict(checks))


def double_root():
    # Clear denominators before reducing. This tests the infinitesimal fibre.
    b, a, t = sp.symbols("beta eps1 eps2")
    u = -2 * a - t
    d = (b - t) * (b - u)
    eye = sp.eye(2)
    table = {}
    indices = range(2)
    for i, j in product(indices, repeat=2):
        e = sp.zeros(2)
        e[i, j] = 1
        table[i, j] = e + (t / b - 1) * int(i == j) * eye / 2
    mm = {
        (i, j): sum((table[i, r] * table[r, j] for r in indices), sp.zeros(2))
        for i, j in product(indices, repeat=2)
    }
    active = 0
    for i, j, k, l in product(indices, repeat=4):
        x, y = table[i, j], table[k, l]
        error = b * (x * y + y * x) + u * (
            int(j == k) * table[i, l] + int(l == i) * table[k, j]
        )
        error += (
            2 * a * int(k == l) * x
            - 2 * a * table[i, l] * table[k, j]
            + a * (int(j == k) * mm[i, l] + int(l == i) * mm[k, j])
        )
        for term in error:
            numerator = sp.cancel(2 * b**2 * term)
            active += bool(numerator)
            assert sp.rem(numerator, d, b) == 0
    c = mm[0, 0] + mm[1, 1]
    assert (c - (3 + t**2 / b**2) * eye / 2).applyfunc(sp.cancel) == sp.zeros(2)
    residual = 2 * b * (b * b - a * a + t * u + a * b * c[0, 0] + a * a * t / b)
    assert sp.cancel(residual - (2 * b - a) * d) == 0
    print(
        "K=2 two-root divisibility A3 entries", active, "A4 factor", sp.factor(residual)
    )


def falling(n, r):
    return prod(range(n - r + 1, n + 1)) if r <= n else 0


def sym(m, n, t):
    # p = beta*d/du, q = u. Factor out beta^m.
    return sum(
        F(comb(m, i) * comb(n, i) * factorial(i) * falling(t, m - i), 2**i)
        for i in range(min(m, n) + 1)
    )


def cubic_tests():
    count = 0
    for n in range(3, 35):
        assert sum((r + 1) * (n - 2 - r) for r in range(n - 2)) == comb(n, 3)
        for t in range(32):
            assert falling(n + t, 3) - falling(t, 3) == 3 * n * sym(2, n - 1, t) + F(
                3 * comb(n, 3), 2
            )
            assert 2 * sym(1, n, t) == 2 * t + n
            count += 1
    print("Weyl cubic and first-jet tests", count)


def cartan():
    # Direct ordered top expression against the tridiagonal reduction.
    rows = 0
    for k in range(2, 7):
        for labels in product([-1, 0, 2], repeat=k - 1):
            weights = [sum(labels[i:]) for i in range(k)]
            x = [
                [int(i == s) - int(i + 1 == s) for s in range(k)] for i in range(k - 1)
            ]
            first, second, central = 3, -5, 7
            third = -k * first - second
            v = [-third * w + central for w in weights]
            c = [
                v[i] - first * sum((k - 1 - r) * labels[r] for r in range(i, k - 1))
                for i in range(k)
            ]
            for i, j in product(range(k - 1), repeat=2):
                top = sum(x[i][r] * x[j][r] * v[r] for r in range(k))
                top += first * sum(
                    x[i][r] * (x[j][s] - x[j][r]) * (weights[r] - weights[s])
                    for r, s in combinations(range(k), 2)
                )
                rhs = (
                    c[i] + c[i + 1] - first * labels[i]
                    if i == j
                    else -c[max(i, j)]
                    if abs(i - j) == 1
                    else 0
                )
                assert top == rhs
                rows += 1
    print("Cartan entries", rows)


if __name__ == "__main__":
    check_colours()
    cartan()
    cubic_tests()
    double_root()
