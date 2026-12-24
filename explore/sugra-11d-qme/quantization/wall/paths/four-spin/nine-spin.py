"""The degree-25 cutoff, both fourth-trace cuts and the last level."""

from itertools import product
from pathlib import Path
import runpy

assert __debug__
base = runpy.run_path(str(Path(__file__).with_name("ten-spin.py")))


def error():
    rows = list(base["high"](25, 0, 9, False))
    # Independent count in q, m, l and s. Solve for b from q-m.
    alt = []
    for h in range(10):
        q = 23 - h
        for m in range(7, q + 1):
            for order in range(m - 6):
                if (m - order) % 2 == 0:
                    continue
                for s, c in product(range(12), (0, 1)):
                    diff = q - m - 2 * s - 4 * c
                    if diff < 0 or diff % 2:
                        continue
                    b = diff // 2
                    x = m - b - c
                    L = 2 * s + m + order
                    if not 0 <= x <= 5 or b > 10 or L <= 13:
                        continue
                    if s + h + bool(order) < 5 and s + b + c + bool(x) < 10:
                        continue
                    alt.append((h, m, order, x, b, c, s, L))
    assert sorted(rows) == sorted(alt) and len(rows) == 12
    assert all(s and int(bool(x)) + b + c + order <= 7
               for h, m, order, x, b, c, s, L in rows if h <= 2)
    assert rows[-2:] == [(3, 8, 1, 5, 3, 0, 3, 15), (4, 7, 0, 5, 2, 0, 4, 15)]
    print("degree 25 h m l x b c s L")
    print(*rows, sep="\n")
    for n in (0, 3):
        upper = 2 * n + 3 + 1 + 2 * 3
        required = (5 - 3) * (10 - 1)
        assert upper < required
        print("three vectors, strict, upper, required", n, upper, required)
    shape = tuple(2 - x for x in (0, 0, 1, 1, 2))
    assert shape == (2, 2, 1, 1, 0)
    assert sum(shape) == 6 and max(shape) <= 3 and 7 - 3 == 4
    print("four vectors, four currents, type", shape)


def lift():
    above = []
    for h in range(10):
        for m, x, b, c, s in base["page"](24, h):
            if x or m % 2 == 0 or 2 * s + m <= 13:
                continue
            above.append((h, b, c, s))
    assert above == [
        (1, 0, 1, 8), (1, 1, 0, 9), (1, 3, 0, 6),
        (3, 0, 1, 7), (3, 1, 0, 8), (5, 1, 0, 7),
    ]
    print("higher h b c s")
    print(*above, sep="\n")
    cuts = []
    for h, s, r in product(range(1, 11), range(12), range(1, 7)):
        if h + 2 * s + 4 * r != 24 or s + r < 8 or (h, r) == (2, 1):
            continue
        assert s + r - 1 < 9
        if r == 1:
            cuts.append((h, s, 2 * s + 1))
    assert cuts == [(4, 8, 17), (6, 7, 15)]
    assert [(h - 1, 1, 0, s) for h, s, _ in cuts] == above[-2:]
    print("pure h s and coupled level", cuts)
    for t in (24, 25):
        last = []
        for h in range(11):
            for m, x, b, c, s in base["page"](t, h):
                order = 13 - 2 * s - m
                if order < 0 or m - order >= 7 or (m - order) % 2 == 0:
                    continue
                for v in range(6):
                    if 2 * s + m + 5 - v < 18:
                        continue
                    assert v == order == 0
                    if b or c:
                        continue
                    assert m == x and x - 2 < 7 and (x - 1) + 1 + 2 * s == 13
                    if x >= 2:
                        assert (x - 2) + 2 * (s + 1) == 13
                    last.append((h, x, s))
        assert last == [(t - 15, x, (13 - x) // 2) for x in (1, 3, 5)]
        print("last symbol at", t, "h x s", last)
    base["singletons"]()


if __name__ == "__main__":
    error()
    lift()
