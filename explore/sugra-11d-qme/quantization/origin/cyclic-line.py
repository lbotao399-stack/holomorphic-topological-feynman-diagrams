"""Normal torsion generators at the first possible exceptional index."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd


def bracket(z, w):
    i, j = z
    k, h = w
    return (i + k - 1, j + h - 1), i * h - j * k


def cycle(n):
    def a(j):
        return n + j, j

    def b(j):
        return j, n + j

    def toric(j):
        return j + 1, j + 1

    sigma = {}

    def pair(x, y, c):
        sigma[x, y] = c
        sigma[y, x] = -c

    pair(b(0), toric(n), 1)
    pair((0, 2 * n), a(1), n + 2)
    pair(a(0), (1, 2 * n + 1), -Fraction(n + 2, 2))

    def gamma(x, y, z):
        return (
            int(z == a(0)) * sigma.get((x, y), 0)
            + int(x == a(0)) * sigma.get((y, z), 0)
            + int(y == a(0)) * sigma.get((z, x), 0)
        )

    # Enumerate every possible split of a label in sigma, including a(0).
    labels = {x for x, _ in sigma}
    triples = set()
    for x in labels:
        for i in range(x[0] + 2):
            for j in range(x[1] + 2):
                y = i, j
                z = x[0] + 1 - i, x[1] + 1 - j
                if min(sum(y), sum(z)) < 3 or (i - j) % n:
                    continue
                if not bracket(y, z)[1]:
                    continue
                assert bracket(y, z)[0] == x and x != a(0)
                for p, q in sigma:
                    if p == x and q not in (y, z):
                        triples.add(tuple(sorted((y, z, q))))
    assert len(triples) == 3
    for x, y, z in triples:
        total = 0
        for i, j, k in ((x, y, z), (y, z, x), (z, x, y)):
            mode, coeff = bracket(i, j)
            total += coeff * sigma.get((mode, k), 0)
        assert not total

    chain = Counter()
    weights = ((n - 1) * (n + 2), -2 * (n * n + 2), n * (n - 1))
    for p, coeff in enumerate(weights):
        j = n - p
        chain[a(p), b(0), toric(j)] += coeff
        for t in range(j):
            chain[a(p + t), b(j - 1 - t), toric(1)] -= coeff * Fraction(j + 1, 2)
    boundary = Counter()
    value = 0
    for (x, y, z), coeff in chain.items():
        assert sum(sum(m) - 2 for m in (x, y, z)) == 4 * n - 4
        assert sum(m[0] - m[1] for m in (x, y, z)) == 0
        value += coeff * gamma(x, y, z)
        for i, j, k in ((x, y, z), (y, z, x), (z, x, y)):
            m, f = bracket(i, j)
            if m != k:
                boundary[tuple(sorted((m, k)))] += coeff * f * (1 if m < k else -1)
    assert not any(boundary.values())
    assert value == (n - 1) * (n + 2)
    return value


def tests():
    print("order N index plane-weight plane-degree frame spectra dimension")
    counts = Counter()
    for k in range(7, 16):
        for n in range(3, k // 2 + 1):
            r = 2 * n - 2
            t = 2 * k - 3
            weight = 2 * (t - r)
            if weight not in (14, 22, 30):
                continue
            degree = 12 if weight == 30 else 9
            spectra = sum(1 for i in range(1, n) if 2 * i < n and gcd(n, i) == 1)
            assert spectra
            for j in range(5):
                for frame in combinations((3, 5, 7, 9), j):
                    if sum(frame) + degree != 4 * n:
                        continue
                    assert 6 + 2 * r - sum(frame) - 2 == degree
                    print(k, n, r, weight, degree, frame, spectra, spectra)
                    counts[k] += spectra
    assert [counts[k] for k in range(7, 16)] == [1, 1, 1, 1, 1, 1, 2, 2, 3]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print("N, pairing")
    for n in range(3, 41):
        value = cycle(n)
        if n <= 8 or n == 40:
            print(n, value)
    tests()
