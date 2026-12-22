"""Bounds on the first two families in the four-spinor kernel."""

from collections import Counter
from itertools import product


def generators(u, v, subset):
    seq = [u - 8, v - 9] + [-8 - k for k in range(2, 11)]
    change = {i - 1 for i in subset}
    if len(change) % 2:
        change.add(0)
    a = sorted((-x if i in change else x for i, x in enumerate(seq)), reverse=True)
    sh = tuple(x + 8 + i for i, x in enumerate(a) if x + 8 + i)
    degree = sum(i - 1 for i in subset) - 1
    assert (
        degree == sum(a[i] + a[j] > 0 for i in range(11) for j in range(i + 1, 11)) - 1
    )
    minimum = sum(sh) // 2 - degree
    assert minimum == 8 * len(subset) + 1 + (u + v) // 2 + (8 - u) * (
        len(subset) % 2
    ) - v * (2 in subset)
    if subset == [2]:
        assert sh == (17 - v, 17 - u)
    if len(subset) == 1 and subset[0] > 2:
        t = subset[0] - 3
        assert sh == (18 + t, 17 - u, v + 1) + (1,) * t
    return minimum


def tests():
    pairs = [(p + b, p - b) for p in range(9) for b in range(p + 1)]
    count = 0
    for u, v in pairs:
        for mask in range(1, 1 << 9):
            subset = [i + 2 for i in range(9) if (mask >> i) & 1]
            a = generators(u, v, subset)
            if len(subset) >= 2:
                assert a >= 17
            count += 1
    print("column types", len(pairs), "shift tests", count)
    tails, caps = [], []
    for h in range(4, 17):
        checks = Counter()
        for u, v in pairs:
            if h == 4 and u > 8:
                continue
            p, b = (u + v) // 2, (u - v) // 2
            if b >= h:
                first = 10 + min(5, 17 - u) + min(5, v + 1) + b - h
                if first < 18:
                    checks["tail excluded"] += 1
                else:
                    assert first == 18 and b == h
                    tails.append((h, u, v))
            if p < h:
                continue
            d = 17 - 2 * p
            for m, a, s in product(range(5), range(9), range(5)):
                remainder = p - h - (2 * m + a + 2 * s)
                if remainder < 0 or remainder % 2:
                    continue
                n = 17 - p - m - a
                k = max(0, (n - max(3, b + m + 1) + 1) // 2)
                assert 2 * k - 2 * s - d >= h + m - max(3, b + m + 1)
                if 2 * k - 2 * s >= d:
                    checks["raising bound"] += 1
                elif b > m + min(n, 5, 15 - n):
                    checks["exterior exclusion"] += 1
                else:
                    assert remainder == 0
                    caps.append((h, u, v, n, a, s, m))
        if checks:
            print("h", h, dict(checks))
    print("tails", tails)
    assert tails == [(5, 12, 2), (5, 13, 3)]
    print("cap cases h u v x Y D Z")
    for row in caps:
        print(*row)
    return caps


tests()
