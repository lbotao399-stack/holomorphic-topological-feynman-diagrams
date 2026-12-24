"""Arithmetic checks for the homogeneous paired source at eleven cycles."""

from collections import Counter
from itertools import product

assert __debug__


def paired():
    total = 0
    # The degree bound for each relative order is 50+7 minus seven
    # positive vector jets and thirteen positive skew letters.
    for u in range(38):
        for m in range(6 + u, 6 + u + 25):
            for v in range(6):
                assert m > 5 - v
                for l in range(u + 1):
                    if (m - l) % 2:
                        assert m - l >= 7
                    total += 1
            for k in range(1, u + 1):
                assert m - 1 - (u - k) >= 6
    print("ordered relative-power tests", total)


def gauge():
    rows = Counter()
    for h in range(5, 9):
        q = 26 - h
        for x, b, c in product(range(6), range(11), range(2)):
            residual = q - x - 3 * b - 5 * c
            if residual < 0 or residual % 2:
                continue
            m = x + b + c
            for l in range(m - 6):
                level = residual + m + l
                assert b + c >= 2
                assert level <= q + x - b - 3 * c - 7 <= q - 4 <= 17
                if level == 17:
                    print("excluded level 17", (h, x, b, c, residual // 2, l))
                    assert b + c
                rows[h] += 1
        q -= 1
        for b, c in product(range(11), range(2)):
            if not (b + c) % 2:
                continue
            residual = q - 3 * b - 5 * c
            if residual < 0 or residual % 2:
                continue
            level = residual + b + c
            assert level <= 17
            if level == 17:
                assert b + c
    print("high orders tested before projection", sorted(rows.items()))
    print("point and outgoing degrees", [(7 - i, 8 - i) for i in (5, 6, 7)])


paired()
gauge()
