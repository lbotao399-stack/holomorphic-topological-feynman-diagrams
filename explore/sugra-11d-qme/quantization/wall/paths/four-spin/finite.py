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
    pairs = [(u, v) for u in range(9) for v in range(u + 1) if (u + v) % 2 == 0]
    count = 0
    for u, v in pairs:
        for mask in range(1, 1 << 9):
            subset = [i + 2 for i in range(9) if (mask >> i) & 1]
            a = generators(u, v, subset)
            if len(subset) >= 2:
                assert a >= 17
            count += 1
    print("column types", len(pairs), "shift tests", count)
    for h in range(4, 17):
        checks = Counter()
        for u, v in pairs:
            p, b = (u + v) // 2, (u - v) // 2
            if 17 - b <= 17 - h:
                assert (h, u, v) == (4, 8, 0)
                assert 15 + 1 < 18
                checks["tail excluded"] += 1
            if p < h:
                continue
            d = 17 - 2 * p
            for m, a, s in product(range(5), range(9), range(5)):
                if 2 * m + a + 2 * s > p - h:
                    continue
                n = 17 - p - m - a
                k = max(0, (n - max(3, b + m + 1) + 1) // 2)
                assert 2 * k - 2 * s - d >= h + m - max(3, b + m + 1)
                if 2 * k - 2 * s < d:
                    assert (h, u, v, n) == (4, 8, 0, 13)
                    assert b > 15 - n
                    checks["exterior exclusion"] += 1
                else:
                    checks["raising bound"] += 1
        if checks:
            print("h", h, dict(checks))


tests()
