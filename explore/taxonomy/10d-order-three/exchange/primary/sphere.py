"""Independent signed checks of the primary disk currents, cubic and graph conversions."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial

import sympy as sp

AXES = tuple(range(5))


def sign(labels):
    return (-1) ** sum(x > y for i, x in enumerate(labels) for y in labels[i + 1 :])


def complement(labels):
    return tuple(x for x in AXES if x not in labels)


def eps(labels):
    return sign(tuple(labels) + complement(labels))


def add(row, word, value):
    row[word] = row.get(word, 0) + value


def canonical(word):
    i = word.index(min(word))
    return word[i:] + word[:i], (-1) ** (i * (len(word) - i))


def currents():
    for k in range(6):
        first, second, target = {}, {}, {}
        for subset in combinations(AXES, k):
            for order in permutations(subset):
                rest = complement(order)
                initial = Fraction((-1) ** k * eps(order), factorial(k + 1))
                for l, axis in enumerate(rest):
                    f = initial * (-1) ** (k + 1 + l)
                    output = rest[:l] + rest[l + 1 :]
                    word, orientation = canonical((axis,) + order)
                    add(first, (word, output), f * orientation)
                    for j, prev in enumerate(order):
                        differentiated = tuple(sorted((axis, prev)))
                        data = (j, differentiated, order[:j] + order[j + 1 :], output)
                        add(second, data, f)
        for subset in combinations(AXES, k + 1):
            for order in permutations(subset):
                word, orientation = canonical(order)
                f = Fraction((-1) ** (k + 1) * eps(order), factorial(k + 1))
                add(target, (word, complement(order)), f * orientation)
        assert first == target
        assert not any(second.values())
    print("closed divergence on all six first-disk currents PASS")


def annulus():
    momenta = [sp.eye(5).col(j) for j in range(5)] + [-sp.ones(5, 1)]
    totals = []
    for r in range(1, 6):
        s = 6 - r
        ans = 0
        for j in range(r):
            x = sp.Matrix.hstack(*(momenta[:j] + momenta[j + 1 : r])) if r > 1 else None
            y = sp.Matrix.hstack(*momenta[r:])
            for subset in combinations(AXES, r - 1):
                other = complement(subset)
                dx = x.extract(subset, range(r - 1)).det() if r > 1 else 1
                dy = y.extract(other, range(s)).det()
                left = Fraction((-1) ** (r - 1 + j) * eps(subset), r) * dx
                right = (-1) ** s * eps(other) * dy
                crossing = (-1) ** (s * s) * sign(other + subset)
                ans += left * right * crossing
        assert ans == (-1) ** r
        totals.append(ans)
    assert [-totals[i] * comb(6, i + 1) // (1 + (i == 2)) for i in range(3)] == [
        6,
        -15,
        10,
    ]
    print("ordered current signs", *totals)
    print("annulus after measured disk products 6 -15 10")


def mixed():
    count = 0
    triples = set()
    for assignment in product(range(3), repeat=5):
        u, v, w = [tuple(i for i in AXES if assignment[i] == j) for j in range(3)]
        i, j, k = map(len, (u, v, w))
        if not i + j:
            continue
        r = i + j
        # Ordered component product and moving the current ghost block past eta.
        bulk = (
            (-1) ** (i * j) * (-1) ** (r * r + r) * eps(sorted(u + v)) * sign(u + v + w)
        )
        direct = (-1) ** (i * j) * sign(u + v)
        assert bulk == direct
        assert (-1) ** (i * j + i + j + comb(i + j - 1, 2)) == -(
            (-1) ** (comb(i, 2) + comb(j, 2))
        )
        triples.add(tuple(sorted((i, j, k))))
        count += 1
    assert len(triples) == 5 and count == 242
    print("mixed product and insertion signs", count, "assignments")
    print("sphere ranks", *sorted(triples))
    for m in range(1, 6):
        for ranks in product(range(6), repeat=m):
            n = 2 + sum(ranks) - 2 * m
            if n < 0:
                continue
            assert n + 1 + sum(5 - k for k in ranks) == 3 + 3 * m
            for pos in range(1, n + 1):
                assert (-1) ** ((pos - 1) * (1 + sum(ranks))) == (-1) ** (
                    (pos - 1) * (n - 1)
                )
    print("brace signs and total derivative order through five bulk inputs PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    currents()
    annulus()
    mixed()
