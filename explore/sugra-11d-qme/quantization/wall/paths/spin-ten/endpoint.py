"""Spatial and trace-count tests for the six-vector contact."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

first = run_path(str(Path(__file__).with_name("first.py")))
pieri, supports = first["pieri"], first["supports"]


def counts(q):
    # Exterior singletons, triples and quintuples, two- and four-form cycles.
    for x, b, c, s, r in product(
        range(6), range(11), range(2), range(1 + q // 2), range(1 + q // 4)
    ):
        if x + 3 * b + 5 * c + 2 * s + 4 * r == q:
            yield x, b, c, s, r


def no_cycle():
    for f in (1, 3, 5):
        shapes = supports(f, 6).get((0, 0), set())
        assert all(0 <= w[4] <= w[0] <= 7 for w in shapes)
        print("first", f, sorted(Counter(w[0] for w in shapes).items()))

    # At negative Clifford grade, every nonsingleton costs a positive excess.
    for i in (0, 1):
        for m in range(-2, 0):
            e = 1 + m + i
            assert e < 0 or 16 - m - e > 15
    for m in (6, 7):
        assert m < 7 + (15 - 2 * m)

    high = [(x, b, c) for x, b, c, s, r in counts(17) if s == r == 0 and x + b + c > 8]
    assert high == [(5, 4, 0)]
    print("high", high)
    return pieri((1,) * 5, (3,) * 4)


def one_strip():
    pure = {(5, 5, 4, 4, 3)} | {(5,) * k + (4,) * (5 - k) for k in range(1, 6)}
    potential = {v for w in pure for v in pieri(w, (1,))}
    for n, shapes in ((10, no_cycle()), (11, potential)):
        lo, hi = min(n - w[0] for w in shapes), max(n - w[4] for w in shapes)
        assert 5 <= lo <= hi <= 9
        # Six active slots and one passive strip.
        assert 8 < lo * 2 and hi + 2 <= 12 and hi + 3 <= 13 and hi + 4 <= 14
        print("one strip", n, len(shapes), lo, hi)


def contact():
    high = []
    for x, b, c, s, r in counts(18):
        m = x + b + c
        for l in range(m - 6):
            if (m - l) % 2:
                high.append((m, l, 2 * (s + r) + m + l))
    assert {(m, l) for m, l, _ in high} == {(8, 1)}
    assert max(L for _, _, L in high) == 13
    print("high error at 18", sorted(Counter(high).items()))
    normalized = [
        2 * (s + r) + b + c for x, b, c, s, r in counts(17) if x == 0 and (b + c) % 2
    ]
    assert max(normalized) == 15
    print("normalized at 17, maximum L", max(normalized))


if __name__ == "__main__":
    assert __debug__
    one_strip()
    contact()
