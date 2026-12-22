"""Joint horizontal-strip bounds on the unshifted section row."""

from collections import Counter


def test(Q, degree, target):
    assert sum(target) == 45 - degree
    stats = Counter()
    for r in range(Q // 4 + 1):
        for s in range((Q - 4 * r) // 2 + 1):
            if not r + s:
                continue
            q = Q - 2 * s - 4 * r
            for delta in range(1 + int(q > 0)):
                k = min(s, r) + delta
                # The hook includes a strip of length l+1. Every other
                # current of Taylor order d_i has one of length d_i+1.
                bound = sum(target[:k]) - k
                stats[k, bound, 45 - Q - bound] += 1
    return sorted(stats.items())


if __name__ == "__main__":
    assert __debug__
    for Q in (17, 18):
        for key, multiplicity in test(Q, 1, (10, 9, 9, 9, 7)):
            k, bound, remaining = key
            assert k <= 3 and bound <= 25 and remaining > 1
            print(
                "letters",
                Q,
                "strips",
                k,
                "max order",
                bound,
                "selected weight at least",
                remaining,
                "profiles",
                multiplicity,
            )
