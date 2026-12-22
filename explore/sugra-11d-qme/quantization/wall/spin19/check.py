"""Joint ranks at cyclic degrees sixteen and eighteen on nineteen letters."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "old18"))
import counts as old

from shear8 import one, partitions
from two8 import two

k = old.k
prior = {(14, 4, 1), (13, 5, 1), (12, 6, 1), (11, 7, 1), (10, 6, 3)}
types = {s for s in partitions(19) if two(s) and not one(s) and s not in prior}
assert __debug__ and len(types) == 101

K = old.transport.colour19()
P = k.char(k.coefficients, 19)
D = k.char(lambda p: sum(k.extra(t, p) for t in k.diag), 19)
mixed = k.char(lambda p: k.extra((8, 4, 4), p), 19)
rel = k.char(lambda p: k.extra((7, 5, 5), p), 19)
for label, c in [("K", K), ("D", D), ("P", P), ("mixed", mixed), ("relation", rel)]:
    print(
        label,
        sum(bool(c[s]) for s in types),
        "types",
        sum(c[s] for s in types),
        "copies",
    )
d = {}
for s in types:
    t = K[s] + D[s] + mixed[s] - P[s] - rel[s]
    assert min(t, K[s] - P[s], D[s] - P[s], mixed[s] - rel[s]) >= 0
    if t:
        d[k.label(s)] = (K[s], mixed[s], D[s], t)
    else:
        assert not K[s] + D[s] + mixed[s]
print("joint", len(d), "types", sum(x[3] for x in d.values()), "pivots")
for l in (here / "columns.txt").read_text().splitlines():
    mode, r, s, a, b, c, t, *cols = l.split()
    assert (int(a), int(b), int(c), int(t)) == d.pop(s) and len(cols) == int(t)
assert not d
