"""Finite degree and cut bounds for the projected spinor equation."""

from collections import Counter
from itertools import product

assert __debug__


def arrows(m):
    # spinor order drop at least one on a positive gauge action
    yield "split", 0, 0, 0
    yield "transport", 0, 0, 0
    yield "insert", 0, 1, 1
    if m:
        yield "multiply", 0, 0, 1
        yield "close", 1, -1, 1
    if m >= 2:
        yield "join", 0, -1, 1


def degree():
    count = Counter()
    for n in range(25, 29):
        for h in range(8):
            q = n - 2 - h
            for a in range(q // 2 + 1):
                for m in range(q - 2 * a + 1):
                    r = 2 * a + m
                    for name, da, dm, drop in arrows(m):
                        dr = 2 * da + dm
                        assert 1 - dr >= 0 and dr - drop <= 0 and dm + drop >= 0
                        if drop and dr == drop:
                            assert name in ("insert", "close")
                        count[name] += 1
                    if n == 26:
                        for v in range(6):
                            if m > 5 - v:
                                continue
                            if n - 2 - r >= 9 or r < 17:
                                assert (r + 5 - v) // 2 < 11
                            elif r == 17 and (r + 5 - v) // 2 >= 11:
                                assert not v
                            if h >= 4:
                                # Longest trace containing a compressed triple.
                                assert 29 - h - v - 2 - 2 * 10 <= 3
                    if n == 27 and r <= 16:
                        assert n - 2 - r >= 9
    print("arrows", sorted(count.items()))
    print("largest discarded R by degree", [(n, n - 2 - 9) for n in range(25, 29)])
    print("bracket R by positive cycle count", [2 * a - 1 for a in range(1, 10)])


def two_lines(left, right):
    if min(left, right) >= 1:
        yield 0, 2
    for short, long in ((left, right), (right, left)):
        if short != 1 and long > 0:
            yield int(short > 0), 1
    if left + right >= 1:
        yield 0, 1
    if left != 1 and right != 1:
        yield int(left > 0) + int(right > 0), 0
    if left + right != 1:
        yield int(left + right > 0), 0


def outer(e, a, m):
    if not e:
        yield 2 * a + m
        return
    for _, da, dm, drop in arrows(m):
        if drop:
            yield from outer(e - 1, a + da, m + dm)


def cuts():
    stats = Counter()
    tests = 0
    for j, g in product(range(26), range(5)):
        for e in range(g + 1):
            size = j + g - e
            for left in range(size + 1):
                for a, m in two_lines(left, size - left):
                    assert 2 * a + m <= min(size, 4)
                    for r in outer(e, a, m):
                        tests += 1
                        assert r <= min(4, size) + e <= min(4 + g, j + g)
                        for name, cycles, ordinary, marked in (
                            ("pure fourth", 5, 3, 2),
                            ("pure chain", 3, 3, None),
                            ("mixed fourth", 5, 4, 2),
                            ("mixed triple", 5, 4, 2),
                            ("mixed chain", 3, 4, None),
                        ):
                            if g <= ordinary and (marked is None or j == marked):
                                stats[name] = max(stats[name], 2 * cycles + r)
    assert stats == {
        "pure fourth": 15, "pure chain": 13, "mixed fourth": 16,
        "mixed triple": 16, "mixed chain": 14,
    }
    print("two-line expansions", tests, sorted(stats.items()))
    other = {
        "direct": 2 * (3 + 1) + 1,
        "scalar or whole beside fourth": 2 * (5 + 1) + 1,
        "crossed": 2 * 3 + 2 + 4 + 2,
        "scalar crossed": 2 * (2 + 1 + 1),
        "whole tree": 2 * (5 + 2) + 1,
        "whole skew": 2 * (5 + 1) + 1,
        "whole spectator": 2 * (3 - 1) + 2 + 4,
        "whole spin": 2 * 3 + 4 + 1 + 3,
    }
    assert max(other.values()) <= 16
    print("other upper bounds", sorted(other.items()))


degree()
cuts()
