"""Check the possible jet orders after varying a component boundary."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
import json


def symmetric(n):
    return range(-n, n + 1, 2)


def invariant(jets):
    # After the Kähler and divergence constraints the holomorphic slots
    # form Sym^{j+2} in dimension two. The k other derivatives form Sym^k.
    if sum(j - k - 2 for _, j, k in jets):
        return 0
    weights = Counter({0: 1})
    for _, j, k in jets:
        for degree in (j + 2, k):
            new = Counter()
            for v in symmetric(degree):
                for u, m in weights.items():
                    new[u + v] += m
            weights = new
    return weights[0] - weights[2]


def shapes():
    possibilities = [(b, j, k) for b in (0, 1) for j in range(2, 9) for k in range(9 - j)]
    counts = Counter()
    balanced = []
    for m in range(1, 5):
        for jets in combinations_with_replacement(possibilities, m):
            if sum(j + k for b, j, k in jets) != 8:
                continue
            if m == 4:
                assert all((j, k) == (2, 0) for b, j, k in jets)
            if not any(k for b, j, k in jets):
                continue
            counts["all"] += 1
            blocks = [[s for s in jets if s[0] == b] for b in (0, 1)]
            if not all(blocks):
                continue
            counts["mixed"] += 1
            dimensions = [invariant(block) for block in blocks]
            assert 0 in dimensions
            if all(sum(j - k - 2 for _, j, k in block) == 0 for block in blocks):
                balanced.append(dict(jets=jets, fixed=dimensions))
                assert m <= 3 and min(map(len, blocks)) == 1
    assert balanced
    # A four-slot current, unlike a boundary, can have no final y derivative.
    assert invariant([(0, 2, 0)] * 2) == 1
    return dict(count=counts, balanced_mixed=balanced)


def length_test():
    # Scale the first metric by r^2 and the second by r^{-2}.
    r = [Fraction(1), Fraction(2), Fraction(1, 2)]
    weights = [Fraction(i, 65025) for i in (65537, -256, -256)]
    for d in (-8, 0, 8):
        assert sum(c * t**d for c, t in zip(weights, r)) == (d == 0)
    # Alternative alternating test on products with equal-volume flat surfaces.
    assert [
        sum((-1) ** (i + j) * v for i in (0, 1) for j in (0, 1) for v in [(1, i, j, i * j)[d]])
        for d in range(4)
    ] == [0, 0, 0, 1]
    return [str(t) for t in weights]


if __name__ == "__main__":
    print(json.dumps(dict(**shapes(), scale_weights=length_test()), indent=2))
