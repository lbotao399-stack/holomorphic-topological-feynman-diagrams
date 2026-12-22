"""Relation maps on transport support through twenty-two letters."""

import sys
from collections import Counter
from fractions import Fraction
from math import factorial
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here.parent / "kernel"), str(here.parent)]
from characters import char, extra, schur_lie  # noqa: E402

from shear8 import one, scalar  # noqa: E402
from straighten import partitions  # noqa: E402
from two8 import two  # noqa: E402

targets = {"D": (13, 5), "C": (12, 6), "B": (11, 5, 2)}
sources = ((10, 6, 3), (12, 6, 1))


def raising(i, j, a, b, c, r):
    """Simple raising operator on F^a H^b G^c applied to D_ij P."""

    def weight(m):
        return (0, 12, 6, 1)[m] + int(i == m) + int(j == m) - 1

    if r == 1:
        if a:
            yield (i, j, a - 1, b, c), a * (weight(1) - weight(2) - b + c - a + 1)
        if b:
            yield (i, j, a, b - 1, c + 1), -b
    else:
        if b:
            yield (i, j, a + 1, b - 1, c), b
        if c:
            yield (i, j, a, b, c - 1), c * (weight(2) - weight(3) - c + 1)
    if i == r + 1:
        yield (r, j, a, b, c), 1
    if j == r + 1:
        yield (*sorted((i, r)), a, b, c), 1


def projector():
    table = {
        (1, 1, 0, 2, 0): 20,
        (1, 1, 1, 1, 1): -4,
        (1, 1, 2, 0, 2): 2,
        (1, 2, 0, 1, 1): 52,
        (1, 2, 1, 0, 2): -26,
        (1, 3, 0, 1, 0): -312,
        (1, 3, 1, 0, 1): 78,
        (2, 2, 0, 0, 2): 156,
        (2, 3, 0, 0, 1): -936,
        (3, 3, 0, 0, 0): 2340,
    }
    for r in (1, 2):
        total = Counter()
        for term, m in table.items():
            i, j, a, b, c = term
            assert a + b == int(i == 1) + int(j == 1)
            assert c - a == int(i == 2) + int(j == 2)
            value = Fraction(m, factorial(a) * factorial(b) * factorial(c))
            for u, k in raising(*term, r):
                total[u] += k * value
        assert not any(total.values())
    print("Highest projection", len(table), "terms, both raising operators zero")


def check():
    assert all(not one(t) or two(t) for t in partitions(20))
    assert all(not scalar(t) or one(t) for t in partitions(21))
    lines = [s.split() for s in (here / "columns.txt").read_text().splitlines()]
    for q, support in [(19, lambda s: True), (20, two), (21, one), (22, scalar)]:
        act = {
            label: char(lambda p, t=t: schur_lie(t, p[1:]) if p[0] == 1 else 0, q)
            for label, t in targets.items()
        }
        rel = [char(lambda p, t=t: extra(t, p), q) for t in sources]
        expected = Counter(
            {(i, t): n for i, d in enumerate(rel) for t, n in d.items() if support(t)}
        )
        tested = Counter()
        totals = [0] * 5
        records = 0
        for n, shape, mask, *line in lines:
            assert int(n) in range(19, 23)
            if int(n) != q:
                continue
            records += 1
            t = tuple(int(k, 36) for k in shape)
            assert sum(t) == q and mask in ("B", "C", "DC", "DCB")
            counts = list(map(int, line[:5]))
            assert len(line) == 5 + sum(counts)
            assert counts[:3] == [act[u][t] if u in mask else 0 for u in targets]
            assert bool(counts[3]) == ("B" in mask)
            assert bool(counts[4]) == ("C" in mask)
            for i, k in enumerate(counts[3:]):
                if k:
                    assert k == expected[i, t]
                    tested[i, t] += k
            totals = [a + b for a, b in zip(totals, counts)]
        assert tested == expected
        print(
            q, "blocks", records, "actions", *totals[:3], "relation images", *totals[3:]
        )


if __name__ == "__main__":
    projector()
    check()
