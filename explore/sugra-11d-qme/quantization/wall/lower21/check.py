"""Remaining two-row tests on the reduced supports at twenty and twenty-one."""

import os
import sys
from math import factorial, prod
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "old18"))
import counts as old

from shear8 import one, partitions, scalar

k = old.k
omit = {(16 - i, i, 1, 1, 1, 1) for i in range(4, 9)}
S = {
    20: {s for s in partitions(20) if one(s) and not scalar(s)} - omit,
    21: {s for s in partitions(21) if scalar(s)} - {(21,), (20, 1), (19, 2)},
}
assert __debug__ and list(map(len, S.values())) == [52, 39]
assert all(
    prod(factorial(i) for i in old.transport.transpose(s)) <= 120960
    for t in S.values()
    for s in t
)
for x, file in [((10, 4), "pairs.txt"), ((6, 6), "sixes.txt")]:
    d = {}
    for n, shapes in S.items():
        m = k.char(lambda p, x=x: k.extra(x, p), n)
        counts = {k.label(s): m[s] for s in shapes if m[s]}
        print(n, *x, len(counts), "types", sum(counts.values()), "copies")
        d.update(counts)
    for line in (here / file).read_text().splitlines():
        r, name, t, a, b, w1, a1, b1, w2, a2, b2, c, *cols = line.split()
        assert int(r) == sum(x) and len(cols) == int(t) == d.pop(name)
        if r == "14":
            assert c == "0"
    assert not d
assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
