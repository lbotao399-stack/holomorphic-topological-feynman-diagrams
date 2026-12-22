"""Counts for the three twenty-one-letter scalar tests on the sl9 chart."""

import os
import sys
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path[:0] = [str(wall / "minimal"), str(wall)]
import check as small

k = small.k
base = small.base
support = [(17, 2, 2), (16, 2, 2, 1), (16, 1, 1, 1, 1, 1)]
assert __debug__ and all(small.shear8.scalar(c) for c in support)

old = small.old
counts = base.schur(small.model, 21)
actual = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), 21)
for t in [(13, 5), (12, 6), (11, 5, 2), (6, 6), (8, 4, 4), (5, 5, 5)]:
    extra = base.schur(lambda p, t=t: old.new(t, p), 21)
    print("higher", t, [extra.get(x, 0) for x in support])
    assert not set(support) & set(extra)
for t in [(10, 4), (15, 3)]:
    extra = base.schur(lambda p, t=t: old.new(t, p), 21)
    print("slots", t, [extra.get(x, 0) for x in support])
expected = {}
for t in support:
    name = k.label(t)
    n = counts[t]
    assert n == actual[t]
    print(name, "source", n, "target", actual[t])
    expected[name] = n

for line in (here / "columns.txt").read_text().splitlines():
    name, raw, marked, *cols = line.split()
    assert expected.pop(name) == int(raw) + int(marked) == len(cols)
assert not expected
