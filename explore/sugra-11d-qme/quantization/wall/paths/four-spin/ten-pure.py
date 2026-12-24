"""Cut bounds on the ninth input and the induced tenth pure change."""

from itertools import product

assert __debug__


def pure():
    for h, r, s in product(range(6, 23), range(1, 6), range(12)):
        if h + 2 * s + 4 * r == 22 and (h, r) != (6, 1):
            yield h, s, r


def spin():
    for h, b, c, r, s in product(range(5, 21), range(7), range(2), range(6), range(11)):
        if h + 3 * b + 5 * c + 2 * s + 4 * r != 20 or not (b + c) % 2:
            continue
        if h == 5 and (b + c != 1 or not r):
            continue
        if (h, b, r) == (7, 3, 1):
            continue
        yield h, s, r, b, c


def theta():
    tests = {}
    for h, s, r in pure():
        if h > 9:
            continue
        tests["skew", h, s, r] = s + r + 2
        if r == 1:
            tests["pure same", h, s, r] = s + 4
            if s:
                tests["spin metric", h, s, r] = s - 1 + 4
        if r <= 2 and s + r >= 2:
            tests["pure distinct", h, s, r] = s + r - 2 + 3
    for h, s, r, b, c in spin():
        if h > 9 or r > 1:
            continue
        n = b + c
        assert n in (1, 3)
        key = h, s, r, b, c
        if not r:
            tests["bivalent", *key] = s + (n + 7) // 2
            if n == 1:
                tests["trivalent path", *key] = s + 4
            else:
                for p in [3] if not c else [3, 5]:
                    tests[f"cut {p}", *key] = s + (n - 1 + p - 1 + 8) // 2
        if s + r:
            tests["current", *key] = s + r - 1 + (3 if n == 1 else (n + 9) // 2)
    assert max(tests.values()) <= 9
    high = {k for k, a in tests.items() if a == 9}
    assert high == {
        ("pure same", 8, 5, 1),
        ("bivalent", 7, 5, 0, 1, 0),
        ("trivalent path", 7, 5, 0, 1, 0),
    }
    print("theta tests through nine", len(tests), "maximum", max(tests.values()))
    for k in sorted(high):
        print("nine before the single-partner test", *k)


def first():
    cases = []
    for h, s, r in pure():
        for g in range(3):
            x = h - 1 + 2 * g
            n = s + r + 2 - g
            assert n <= 8
            if n == 8:
                cases.append(("tree", h, s, r, x, s + 2 - g, r))
        assert s + r < 8 and s + r + 1 < 8
        for v in range(6):
            if s:
                assert s + r - 1 + (5 - v) // 2 < 8
    for h, s, r, b, c in spin():
        for v in range(6):
            n = s + r + (b + c + 5 - v) // 2
            assert n <= 8
            if n == 8:
                assert (b, c, v) == (1, 0, 0)
                cases.append(("spin", h, s, r, h, s + 2, r + 1))
    assert sorted(cases) == [
        ("spin", 5, 4, 1, 5, 6, 2),
        ("spin", 7, 5, 0, 7, 7, 1),
        ("tree", 6, 4, 2, 5, 6, 2),
        ("tree", 8, 5, 1, 7, 7, 1),
    ]
    for k in sorted(cases):
        print("V at eight cycles, input and output h s r", *k)


def tenth():
    for j in range(8, 13):
        h = 24 - 2 * j
        assert h + 1 <= 9
        print("metric j h outgoing m", j, h, h + 1, 21 - j)
        for g in range(j + 1):
            x, w = h + 2 * g, j - g
            m = x + w - 3
            assert x + 2 * w == 24 and m + w == 21
            assert 20 == m + w - 1
    for r in range(1, 5):
        s = 12 - 2 * r
        k = max((s - i, s - i, i, i, 0)[5 - r] for i in range(1 + s // 2))
        assert k < 10 - r
        print("scalar s r maximum required", s, r, k, 10 - r)
    choices = []
    for h, s, r in product(range(1, 10), range(12), range(1, 7)):
        if h + 2 * s + 4 * r != 24 or s + r < 8 or (h, r) == (2, 1):
            continue
        if r >= 2:
            assert s + r - 1 < 10
            continue
        choices.append((h, s, r, s + r + 1, 2 * s + 1))
    assert choices == [(4, 8, 1, 10, 17), (6, 7, 1, 9, 15)]
    for k in choices:
        print("one fourth trace h s r double-cut maximum bracket level", *k)
    for g in range(9):
        h, w = 8 + 2 * g, 8 - g
        for x, y, m in [(h - 1, w + 2, 13 + g), (h + 3, w, 15 + g)]:
            assert x + 2 * y == 27 and x + y == m + 4
            if x <= 9:
                assert x in (7, 9) and g == (x - 7) // 2
                print("bulk shift replacements h w m", g, x, y, m)


theta()
first()
tenth()
