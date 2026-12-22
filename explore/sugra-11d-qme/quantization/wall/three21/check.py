"""Independent counts for three equal rows on twenty and twenty-one letters."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
wall = here.parent
sys.path[:0] = [str(wall / "kernel"), str(wall)]
from characters import char, extra, label

from shear8 import one, partitions, scalar

assert __debug__
counts = {}
for q in (20, 21):
    support = {
        s for s in partitions(q) if (one(s) and not scalar(s) if q == 20 else scalar(s))
    }
    if q == 21:
        support -= {(21,), (20, 1), (19, 2)}
    assert len(support) == (57 if q == 20 else 39)
    mult = char(lambda p: extra((5, 5, 5), p), q)
    d = {label(s): mult[s] for s in support if mult[s]}
    print(q, len(d), "types", sum(d.values()), "copies")
    counts.update(d)
for line in (here / "columns.txt").read_text().splitlines():
    name, m, bit, *cols = line.split()
    assert bit in {"0", "1"}
    assert len(cols) == int(m) == counts.pop(name)
assert not counts
