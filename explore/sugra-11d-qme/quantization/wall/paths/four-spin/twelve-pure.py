"""Twelve metric currents. Combinatorial bounds on the first two insertions."""

from itertools import product

assert __debug__


def fifth_row():
    for b, c, r in product(range(6), range(2), range(5)):
        difference = 17 - 3 * b - 5 * c - 4 * r
        if difference < 0 or difference % 2:
            continue
        if b + c == 1 or (b, c, r) == (3, 0, 0):
            yield b, c, difference // 2, r


def theta(b, c, s, r):
    paths = b + c
    if not r:
        yield s + (paths + 7) // 2
        for length, number in ((3, b), (5, c)):
            if number:
                yield s + (4 if paths == 1 else (paths - 1 + length - 1 + 8) // 2)
    if s + r and r <= 1:
        yield s + r - 1 + (3 if paths == 1 else (paths + 1 + 8) // 2)


def first_source():
    rows = sorted(fifth_row())
    assert len(rows) == 9
    for b, c, s, r in rows:
        extra = [s + r + (b + c + 5 - v) // 2 for v in range(3)]
        assert extra[0] <= 10 and extra[1] < 10
        if extra[0] == 10:
            assert (b, c, s, r) == (1, 0, 7, 0)
        second = max(theta(b, c, s, r), default=0)
        assert second <= 11
        print("J2(5)", b, c, s, r, "first", *extra, "second", second)
    for r in range(1, 5):
        s = 9 - 2 * r
        a = s + r
        assert a + 2 <= 10 and (a + 2 != 10 or r == 1)
        assert a + 1 <= 9 and a - 1 + 5 // 2 <= 9
    for s, retained_fourth in ((5, 0), (4, 0), (3, 1), (3, 0)):
        assert s + retained_fourth + 4 <= 9
        assert s + 2 + retained_fourth + 4 <= 11
    print("single symmetric trace, upper cycles after B", 9, "after tree and B", 11)
    # Gauge degree q and Clifford count m at fixed 2a+m.
    for q, level in ((15, 15), (16, 15), (16, 16)):
        sizes = [
            (a, level - 2 * a)
            for a in range(level // 2 + 1)
            if q == level or level - 2 * a > 0
        ]
        if q == 15:
            assert all(m % 2 and m >= 1 for a, m in sizes)
        print("q and 2a+m", q, level, "cycle and path counts", sizes)


def eleventh_change():
    for j in range(10, 14):
        h = 26 - 2 * j
        assert h + 1 <= 7
        for i in range(j + 1):
            w, x = j - i, h + 2 * i
            power = x + w - 3
            assert power + w == 23
            assert 2 * power == 20 + x
        print("K0 cycles, h, outgoing, first power", j, h, h + 1, h + j - 3)
    surviving = []
    for h in range(0, 7, 2):
        for r in range(1, 7):
            s = (26 - h) // 2 - 2 * r
            if s + r < 10:
                continue
            if not h:
                bound = max((s - i, s - i, i, i, 0)[5 - r] for i in range(s // 2 + 1))
                assert bound < 11 - r
                print("Darboux r, s, maximum, required", r, s, bound, 11 - r)
                continue
            if (h, r) == (2, 1):
                assert s == 10
                continue
            assert s + r == 10
            surviving.append((h, s, r))
    assert surviving == [(2, 8, 2), (4, 9, 1)]
    print("surviving K0 (h,s,r)", surviving)


if __name__ == "__main__":
    first_source()
    eleventh_change()
