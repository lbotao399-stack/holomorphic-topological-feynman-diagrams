"""Finite checks for the generic invertible-pencil comparison."""

from itertools import combinations, product
from math import gcd


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def triples(total):
    for i in range(total + 1):
        for j in range(total - i + 1):
            yield i, j, total - i - j


def rank(matrix):
    if any(
        matrix[i][k] * matrix[j][l] != matrix[j][k] * matrix[i][l]
        for i, j in combinations(range(3), 2)
        for k, l in combinations(range(3), 2)
    ):
        return 2
    return int(any(any(row) for row in matrix))


def spectra(bound):
    lam = 1, 100, -101
    assert sum(lam) == 0 and all(lam)
    exceptional = set()
    survivors = []
    boundary = interior = 0
    for j in range(2, bound + 1):
        weights = {
            tuple(x - int(u == axis) for u, x in enumerate(alpha))
            for alpha in triples(j)
            for axis in range(3)
        }
        surviving = 0
        for g in weights:
            a, b, c = g
            if a != b or b != c:
                v = b - c, c - a, a - b
                if all(v):
                    d = gcd(*v)
                    positive = [abs(x) // d for x in v]
                    exceptional.add((max(positive), min(positive)))
            q = dot(g, lam)
            if -1 in g:
                # Only the component on that axis is polynomial.
                assert q != 0
                boundary += 1
                continue
            # Every column of [V,My]+div(V)My has zero divergence.
            div = tuple(x + 1 for x in g)
            matrix = [
                [lam[i] * div[k] - q * int(i == k) for i in range(3)] for k in range(3)
            ]
            assert all(dot(col, div) == 0 for col in matrix)
            expected = int(a == b == c)
            assert 2 - rank(matrix) == expected == int(q == 0)
            surviving += expected
            interior += 1
        if surviving:
            assert surviving == 1
            survivors.append(j)
    assert survivors == list(range(4, bound + 1, 3))
    # N=2 is a collision. For distinct roots the shortest additional
    # weight has exponents (-1,l-1,N-1) with l <= N/2.
    expected = {
        (n, l)
        for n in range(2, bound + 2)
        for l in range(1, n // 2 + 1)
        if gcd(n, l) == 1 and n + l - 2 <= bound
    }
    assert expected == exceptional
    print("normal exponent blocks", boundary, "boundary", interior, "interior")
    print("surviving orders", *survivors)
    print("collision", (2, 1), "distinct exceptional spectra", len(exceptional) - 1)
    print(
        "numbers by N starting at 2",
        *(sum(n == j for n, _ in exceptional) for j in range(2, bound + 2)),
    )


def replace(exterior, symmetric, transpose):
    for i, (odd, even) in enumerate(zip(exterior, symmetric)):
        if transpose:
            if odd or not even:
                continue
            value = even * (i + 1)
        else:
            if not odd:
                continue
            value = 1
        sign = (-1) ** sum(exterior[:i])
        c = list(exterior)
        z = list(symmetric)
        c[i] = 1 - c[i]
        z[i] += 1 - 2 * int(transpose)
        yield sign * value, tuple(c), tuple(z)


def homotopy():
    count = 0
    for exterior in product(range(2), repeat=4):
        for symmetric in product(range(4), repeat=4):
            total = dot(range(1, 5), [a + b for a, b in zip(exterior, symmetric)])
            result = {}
            for order in (False, True):
                for x, u, v in replace(exterior, symmetric, order):
                    for y, c, z in replace(u, v, not order):
                        key = c, z
                        result[key] = result.get(key, 0) + x * y
            key = exterior, symmetric
            result[key] = result.get(key, 0) - total
            assert not any(result.values())
            count += 1
    print("weighted anticommutator monomials", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print("independent equations", 40 - (6 + 8))
    print("linear slots after supported pairs", 24 - 6 - 1)
    assert 13 + 2 + 3 - 1 == 24 - 6 - 1
    for t, cutoff in ((11, 50), (13, 115)):
        print("T", t, "positive excess bounds", 4 * t + 18, 4 * t + 27)
        assert 4 * t + 27 < 2 * (cutoff + 1) - 3
    spectra(50)
    homotopy()
