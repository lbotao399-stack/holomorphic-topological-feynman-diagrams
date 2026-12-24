"""Cut support in the eleventh metric projection of the twelfth source."""

from collections import Counter
from itertools import product

assert __debug__


def short(h, p):
    # The trace containing the p-fold symmetric word after compression.
    q = 29 - h
    size = q - p + 1 - 2 * 10
    assert h >= 4 and size <= 3
    return max(0, size)


def cuts(orders, k):
    for row in product(*(range(min(k, p) + 1) for p in orders)):
        if sum(row) == k:
            yield row


def direct():
    stats = Counter()
    for s in range(7):
        for r in range(1, 5):
            if 2 * s + 4 * r != 16 or r == 1:
                continue
            for spin in range(min(s, 2) + 1):
                orders = (4,) * r + (2,) * (s - spin)
                for k in range(max(2, 2 * spin), 5):
                    for row in cuts(orders, k - 2 * spin):
                        if 0 in row[:r]:
                            stats["fourth"] += 1
                        elif 1 in row[:r]:
                            stats["triple"] += 1
                            assert short(6, 3) <= 3
                        else:
                            assert k == 4 and not spin and row[:r] == (2, 2)
                            assert s + r + k - 1 <= 9
                            stats["tree"] += 1
    print("P six open", sorted(stats.items()))
    stats.clear()
    for h, s, r, p in product((5, 7), range(5), range(1, 4), (3, 5)):
        if h + 2 * s + 4 * r + p != 20:
            continue
        for spin in range(min(s, 1) + 1):
            orders = (4,) * r + (2,) * (s - spin) + (p,)
            for k in range(2 + 2 * spin, 5):
                for row in cuts(orders, k - 2 - 2 * spin):
                    if 0 in row[:r]:
                        stats["fourth"] += 1
                    elif 1 in row[:r]:
                        assert short(h, 3) <= 3
                        stats["triple"] += 1
                    else:
                        assert not row[-1]
                        assert short(h, p) <= 3
                        stats["bilinear"] += 1
    print("single path with fourth open", sorted(stats.items()))
    for p in (3, 5):
        print("whole product B3 B", p, "maximum compressed labels", 25 - 2 - p + 1)
        assert 25 - 2 - p + 1 < 22
    for loops in (1, 2):
        for b in range(1, 5 * loops + 2):
            c, o = b + 2, 5 * loops + 1 - b
            a = c + o + 1 - b - loops
            for mu in range(loops):
                assert a - o + mu <= 2
    print("mixed open components at most", 2)


def primitive():
    print("short trace maximum at h=4,...,7", [short(h, 3) for h in range(4, 8)])
    print("short quintuple maximum", [short(h, 5) for h in range(4, 8)])
    for p, t in ((3, 3), (3, 5), (5, 3)):
        for row in [(0, 0), (1, 0), (0, 1)]:
            labels = [v for v, hit in zip((p, t), row, strict=True) if not hit]
            assert labels and max(short(4, v) for v in labels) <= 3
    counts = {
        "bulk": 7 + 3,
        "open": 7 + 2,
        "mixed": 7 + 1,
        "skew theta": 7 + 2,
        "split theta": 7 - 1 + 3 + 1,
        "whole Q two flags": 6 + (1 + 7) // 2,
        "whole Q third on cycle": 6 - 1 + (1 + 1 + 8) // 2,
        "whole Q third on path": 6 + 3 + 1,
    }
    assert max(counts.values()) == 10
    print("primitive maxima", sorted(counts.items()))


direct()
primitive()
