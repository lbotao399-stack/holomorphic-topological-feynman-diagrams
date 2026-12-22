"""First brackets on twenty initial slots of the smaller colour model."""

import os
import sys
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "old18"))
import counts as old

from shear8 import partitions, scalar

k = old.k
groups = (
    (),
    (8,),
    (12,),
    (14,),
    (6, 6),
    (10, 4),
    (8, 8),
    (18,),
    (15, 3),
    (20,),
    (12, 8),
)


@cache
def high(s, p):
    if s == (12, 8):
        return sum(k.cyclic(8, a) * k.cyclic(12, b) for a, b in k.split(p))
    if s == (8, 8):
        return k.double(p)
    if not s:
        return int(not p)
    return k.extra(s, p)


def high_bracket(s, p):
    return sum(
        old.h1.metrics(a) * high(s, b) for a, b in k.split(p) if sum(b) == sum(s) + 1
    )


def metric_bracket(s, p):
    return sum(
        old.bracket((2,), a) * old.h1.metrics(u) * high(s, v)
        for a, b in k.split(p)
        if sum(a) == 3
        for u, v in k.split(b)
        if sum(v) == sum(s)
    )


if __name__ == "__main__":
    assert __debug__
    S = {t for t in partitions(21) if scalar(t)}
    assert len(S) == 42 and all(len(t) < 3 or t[2] <= 2 for t in S)
    d = k.char(
        lambda p: sum(high_bracket(s, p) + metric_bracket(s, p) for s in groups), 21
    )
    expected = {k.label(t): d[t] for t in S if d[t]}
    assert len(expected) == 29 and sum(expected.values()) == 754
    print("first bracket", len(expected), "types", sum(expected.values()), "copies")
    for line in (here / "columns.txt").read_text().splitlines():
        name, m, *cols = line.split()
        assert len(cols) == int(m) == expected.pop(name)
    assert not expected
