"""Full degree-20 planar chains of weight 32 at the eighth order."""

from collections import Counter
from itertools import combinations, product


def main():
    # The twenty smallest weights fill the Hamiltonians of degrees 1 through 5.
    baseline = [h for h in range(1, 6) for _ in range(h + 1)]
    minimum = sum(h - 2 for h in baseline)
    assert len(baseline) == 20 and minimum == 30
    # Replacing any filled letter by degree 8 or higher costs at least 3.
    degrees = range(1, max(baseline) + 32 - minimum + 1)
    profiles = {}
    for counts in product(*(range(h + 2) for h in degrees)):
        if sum(counts) != 20:
            continue
        if sum((h - 2) * c for h, c in zip(degrees, counts)) != 32:
            continue
        weights = Counter({0: 1})
        for h, c in zip(degrees, counts):
            basis = range(-h, h + 1, 2)
            factor = [sum(t) for t in combinations(basis, c)]
            weights = convolve(weights, factor)
        assert weights[0] == weights[2]
        profiles[counts] = weights[0]
        print(
            counts,
            "zero",
            weights[0],
            "two",
            weights[2],
            "singlets",
            weights[0] - weights[2],
        )
    assert len(profiles) == 3
    assert sorted(profiles.values()) == [5, 6, 35]


def convolve(weights, factor):
    out = Counter()
    for i, n in weights.items():
        for j in factor:
            out[i + j] += n
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
