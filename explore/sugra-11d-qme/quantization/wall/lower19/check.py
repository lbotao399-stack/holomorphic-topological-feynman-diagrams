"""Multiplicities and lower cyclic projection checks at nineteen letters."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(root / "old18"))
import counts as old

from shear8 import one, partitions
from two8 import two

k = old.k
prior = {(14, 4, 1), (13, 5, 1), (12, 6, 1), (11, 7, 1), (10, 6, 3)}
types = {s for s in partitions(19) if two(s) and not one(s) and s not in prior}
assert __debug__ and len(types) == 101
assert all(len(s) <= 8 and s[2] < 5 for s in types)


def test(x, file):
    mult = k.char(lambda p: k.extra(x, p), 19)
    d = {k.label(s): mult[s] for s in types if mult[s]}
    print(*x, len(d), "types", sum(d.values()), "copies")
    for line in (here / file).read_text().splitlines():
        if x == (5, 5, 5):
            name, t, e, *cols = line.split()
            assert e in {"0", "1"}
        else:
            r, name, t, _a, _b, _w1, _u, _v, _w2, _u2, _v2, c, *cols = line.split()
            assert int(r) == sum(x)
            if int(r) == 14:
                assert c == "0"
        assert len(cols) == int(t) == d.pop(name)
    assert not d


test((6, 6), "sixes.txt")
test((10, 4), "pairs.txt")
test((5, 5, 5), "three.txt")


def metric555(p):
    return sum(
        old.previous_metric(a) * k.extra((5, 5, 5), b)
        for a, b in k.split(p)
        if a and sum(b) >= 15
    )


c = k.char(metric555, 19)
print(
    "three rows with a metric",
    sum(c[s] > 0 for s in types),
    "types",
    sum(c[s] for s in types),
    "copies",
)
assert not k.char(lambda p: k.extra((5, 5, 5), p), 17)[10, 4, 1, 1, 1]
assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
