"""Filtered two-spinor differential at determinant eleven."""

from collections import Counter
from itertools import product

assert __debug__


def arrows(h, q, a, m, order):
    yield "split", (h, q + 1, a, m, order)
    for j in range(order + 1):
        yield "vector", (h + 1, q, a, m, order - j)
    for j in range(1, order + 1):
        yield "insert", (h, q + 1, a, m + 1, order - j)
        if m:
            yield "multiply", (h, q + 1, a, m, order - j)
            yield "close", (h, q + 1, a + 1, m - 1, order - j)
        if m >= 2:
            yield "join", (h, q + 1, a, m - 1, order - j)


def key(h, q, a, m, order):
    r = 2 * a + m
    return h + q - r, -r - order, -m - order


def small(a, m):
    r = 2 * a + m
    return r <= 16 and (m <= 5 or (m == 6 and r <= 14))


def checks():
    stats = Counter()
    for h, a, m in product(range(8), range(9), range(17)):
        q = 25 - h
        r = 2 * a + m
        if r > 16:
            continue
        for order in range(17 - r, 55 - q + 1):
            if (m - order) % 2 == 0:
                continue
            stats["full sources"] += 1
            start = key(h, q, a, m, order)
            assert start[0] >= 9 and order > 0
            leads = []
            for name, target in arrows(h, q, a, m, order):
                assert key(*target) >= start
                if key(*target) == start:
                    leads.append((name, target))
            assert leads == [("insert", (h, q + 1, a, m + 1, order - 1))]
            if small(a, m):
                stats["cutoff sources"] += 1
                assert (m + 1) - (order - 1) < 7
            if not m:
                continue
            pre = (h, q - 1, a, m - 1, order + 1)
            assert key(*pre) == start and r - 1 <= 15
            for _, target in arrows(*pre):
                stats["primitive arrows"] += 1
                _, _, aa, mm, _ = target
                assert key(*target) >= start and mm <= m and 2 * aa + mm <= r
                if small(a, m):
                    assert small(aa, mm)
    print("filtered arrows", sorted(stats.items()))


def step(mask, powers, i, wedge):
    exponent = powers[i]
    bit = 1 << i
    if (bool(mask & bit) == wedge) or (wedge and not exponent):
        return 0, (mask, powers)
    sign = (-1) ** (mask & (bit - 1)).bit_count()
    new = list(powers)
    new[i] += -1 if wedge else 1
    return sign * (exponent if wedge else 1), (mask ^ bit, tuple(new))


def contraction():
    # Each fixed pair of directions depends only on its two exponents
    # and the five occupancy bits. At most 37 derivatives can be on a
    # relative spinor in this sector, with bound 55-(25-7).
    count = 0
    for i, j in product(range(5), repeat=2):
        for x in range(38):
            for y in range(38 - x if i != j else 1):
                p = [0] * 5
                p[j], p[i] = y, x
                powers = tuple(p)
                for mask in range(32):
                    a, first = step(mask, powers, i, True)
                    b, t = step(*first, j, False)
                    c, second = step(mask, powers, j, False)
                    d, u = step(*second, i, True)
                    if a * b and c * d:
                        assert t == u
                    expected = x + ((mask >> i) & 1) if i == j else 0
                    assert a * b + c * d == expected
                    if expected:
                        assert (t if a * b else u) == (mask, powers)
                    count += 1
    print("singleton direction-pair tests", count)


def crossed():
    stats = Counter()
    for s, gauge in product(range(5), range(5)):
        for a0, m in product(range(4), range(7)):
            if 2 * a0 + m > gauge + 2:
                continue
            # Six distinct paths force the opened labels into different
            # paths. One reconnection can otherwise add at most one cycle.
            da = int(m < 6)
            r = 2 * (s + a0 + da) + m
            assert small(s + a0 + da, m)
            stats[m] = max(stats[m], r)
    print("crossed m, maximal R", sorted(stats.items()))


checks()
contraction()
crossed()
