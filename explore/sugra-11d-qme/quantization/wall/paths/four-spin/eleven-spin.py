"""Support and filtration checks for the homogeneous eleventh pair."""

from collections import Counter
from itertools import product

assert __debug__


def pure():
    cases = []
    maxima = {}
    for h, s, r in product(range(10), range(14), range(1, 7)):
        if h + 2 * s + 4 * r != 26 or s + r < 9:
            continue
        if not h:
            rows = [(s - i, s - i, i, i, 0) for i in range(s // 2 + 1)]
            maxima[r] = max(row[5 - r] for row in rows)
            assert maxima[r] < 11 - r
        elif s + r >= 10 and (h, s, r) != (2, 10, 1):
            cases.append((h, s, r))
            assert s + r - 1 < 11
    assert cases == [(2, 8, 2), (4, 9, 1)]
    print("Darboux bounds", sorted(maxima.items()))
    print("pure", cases)


def high():
    rows = []
    for h, x, b, c, s in product(range(5), range(6), range(11), range(2), range(13)):
        if 25 - h != x + 3 * b + 5 * c + 2 * s:
            continue
        m = x + b + c
        for l in range(m - 6):
            level = 2 * s + m + l
            if not (m - l) % 2 or level < 17:
                continue
            if level == 17 and b + c:
                continue
            rows.append((h, x, b, c, s, m, l, level))
            assert h <= 2 and s > 0 and 1 + b + c + l <= 7
    assert len(rows) == 6
    print("high h x b c s m l L")
    for row in rows:
        print(*row)
    count = 0
    for h in range(5, 8):
        q = 25 - h
        for m, x in product(range(7, q + 1), range(6)):
            for a in range((q - m) // 2 + 1):
                r = 2 * a + m
                for l in range(m - 6):
                    if r + l < 17 or not (m - l) % 2:
                        continue
                    assert q - r <= m + 1 - h < 2 * (m - x)
                    count += 1
    print("excluded high types at five through seven", count)


def remaining():
    rows = []
    for h, b, c, s in product(range(8), range(11), range(2), range(13)):
        if h + 3 * b + 5 * c + 2 * s != 24:
            continue
        if 2 * s + b + c > 17 and (b + c) % 2:
            rows.append((h, b, c, s))
    assert rows == [(1, 0, 1, 9), (1, 1, 0, 10), (3, 1, 0, 9)]
    print("remaining h b c s", rows)
    for n, h, r in product(range(25, 28), range(5, 8), range(17, 26, 2)):
        excess = n - 2 - h - r
        assert excess <= (3 if r == 17 else 1)


def arrows(m, l):
    yield "split", 0, 0, 0
    for drop in range(l + 1):
        yield "vector", 0, 0, drop
    for drop in range(1, l + 1):
        yield "insert", 0, 1, drop
        if m:
            yield "multiply", 0, 0, drop
            yield "close", 1, -1, drop
        if m >= 2:
            yield "join", 0, -1, drop


def filtered():
    stats = Counter()
    for a, m in product(range(9), range(17)):
        r = 2 * a + m
        if r > 16:
            continue
        # 55+h derivatives, h positive vectors, q=25-h positive skew jets.
        for l in range(17 - r, 38):
            if (m - l) % 2 != 1:
                continue
            assert l > 0
            leading = []
            for name, da, dm, drop in arrows(m, l):
                dr = 2 * da + dm
                key = 1 - dr, drop - dr, drop - dm
                assert min(key) >= 0
                if not any(key):
                    leading.append((name, da, dm, drop))
                if m <= 6 and m + dm - l + drop >= 7 and r + dr + l - drop >= 17:
                    assert m == 6 and r == 16 and name == "insert" and l == drop
                    stats["top output"] += 1
                stats[name] += 1
            assert leading == [("insert", 0, 1, 1)]
    print("filtered arrows", sorted(stats.items()))


def top():
    # Four ordinary actions outside two lines. Among the six singletons
    # the mark and the determinant can spend at most two further momenta.
    cases = []
    for order in (0, 1):
        for determinant_relative in (0, 1):
            for mark_relative in range(order + 1):
                l = determinant_relative + mark_relative
                if not l % 2:
                    continue
                first = 6 - (1 + order - l)
                assert l == 1 and first + 1 > 5
                cases.append((order, determinant_relative, mark_relative, first))
    print("top mark order, determinant and mark powers, first jets at least", cases)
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


pure()
high()
remaining()
filtered()
top()
contraction()
