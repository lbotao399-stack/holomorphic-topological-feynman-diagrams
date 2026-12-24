"""Interior and wall contacts through six vectors at determinant thirteen."""

from fractions import Fraction
from math import comb
from pathlib import Path
from runpy import run_path

assert __debug__
backgrounds = run_path(str(Path(__file__).with_name("twelve.py")))["backgrounds"]


def lower():
    for n, first in ((10, 17), (11, 11), (12, 9)):
        for loops in range(14 - n):
            counts = []
            for bg in backgrounds(13 - n - loops):
                positive = sum(not other_wall for _, other_wall in bg)
                if not loops:
                    if not positive:
                        counts.append(first)
                    continue
                # b includes the bulk mark. Each further vertex contributes
                # at least two vectors unless it is of positive order.
                for b in range(positive + 1, 5 * loops + 2):
                    h = first + 2 * (b - 1 - positive) - (b - 1 + loops)
                    assert h >= first - (13 - n) > 6
                    counts.append(h)
            assert all(i > 6 for i in counts)
            print("lower bulk", n, loops, min(counts, default="absent"))


def loss(step, loops, pairs):
    # A star or an open bracket at tree order. A marked spinor
    # cannot disappear singly on the pure restriction.
    if not loops:
        return None if pairs else 1
    candidates = []
    for bg in backgrounds(step - loops):
        positive = sum(not other_wall for _, other_wall in bg)
        for b in range(positive, 5 * loops + 2):
            if not bg and b:
                continue
            if pairs > loops or (b and pairs == loops):
                continue
            j = b if b < 5 or not positive else b + loops
            for k in range(max(2 * pairs, 1), loops + 2):
                # At most k-2*pairs old vectors can be lost.
                candidates.append(min(k - 2 * pairs, j - 2 * (b - positive)))
    return max(candidates, default=None)


def cutoffs():
    for step, expected in enumerate(
        ((7, 6, None), (7, 6, None), (8, 7, 6), (8, 7, 6)), 1
    ):
        row = []
        for pairs in range(4):
            losses = [loss(step, l, pairs) for l in range(step + 1)]
            print("T", step, "pairs", pairs, "loss by loop", losses)
            if step == 4 and pairs == 0:
                assert losses == [1, 2, 2, 1, 0]
            row.append(max((6 + i for i in losses if i is not None), default=None))
        assert tuple(row) == (*expected, None)
        print("H", 13 - step, "input limits", *row)
    starts = (8, 7, 6)
    for h in range(7):
        possible = []
        for pairs, first in enumerate(starts):
            for loops in range(5):
                change = loss(4, loops, pairs)
                if change is None or first > h + change:
                    continue
                assert first == h + change and h == 6
                possible.append((pairs, first, loops))
        if h == 6:
            print("T4 pairs input loop", possible)
            assert possible == [
                (0, 8, 1),
                (0, 8, 2),
                (1, 7, 2),
                (1, 7, 3),
                (2, 6, 3),
                (2, 6, 4),
            ]


def projection():
    values = []
    for w in range(13, 16):
        h, m = 31 - 2 * w, 27 - w
        assert h + w == m + 4 and h + 2 * (w - 13) == 5
        values.append(comb(w, 13) * Fraction(-1, 2) ** (w - 13))
        print("metric projection h w m multiplier", h, w, m, values[-1])
        if w >= 14:
            assert h - 1 + 2 * (w - 13) == 4
    assert values == [1, -7, Fraction(105, 4)]
    # Both partners of the order-twelve changes in the bulk.
    for h in (1, 3, 5):
        partner = [h + 1 - i for i in (0, 4) if h + 1 >= i]
        assert all(x in (0, 2, 4, 6) for x in partner)
        print("twelfth inputs at", h, partner)


if __name__ == "__main__":
    lower()
    cutoffs()
    projection()
