"""Coverage of the bracket comparison at eighteen letters."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(root / "old18"))
import counts as old

from shear8 import partitions
from two8 import two


def previous():
    scalar = {s for s in partitions(18) if old.transport.keep(s)}
    one = {
        tuple(int(c, 36) for c in name)
        for name in (root / "h1/replay.log").read_text().splitlines()[1].split()
    }
    previous = {s for s in partitions(18) if two(s)}
    assert (len(scalar), len(one), len(previous)) == (7, 26, 82)
    return previous | scalar | one | {(11, 5, 2), (9, 6, 3)}


def rows(name):
    for line in (here / name).read_text().splitlines():
        yield line.split()


assert __debug__
k = old.k
needed = {s for s in partitions(18) if len(s) <= 8}
prior = previous()
types = needed - prior
assert len(needed) == 288 and len(types) == 205
print(
    "height at most eight",
    len(needed),
    "previous",
    len(needed & prior),
    "other types",
    len(types),
)
K = k.char(k.model, 18)
P = k.char(k.coefficients, 18)
D = k.char(lambda p: sum(k.extra(t, p) for t in k.diag), 18)
odd = k.char(lambda p: sum(k.extra(t, p) for t in k.odd), 18)
mixed = k.char(lambda p: k.extra((8, 4, 4), p), 18)
rel = k.char(lambda p: k.extra((7, 5, 5), p), 18)
assert sum(rel.values()) == sum(rel[s] for s in types) == 9
assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
diag = {k.label(s): D[s] for s in types if D[s]}
print("double octic", len(diag), sum(diag.values()))
for d, name, n, *cols in rows("diag.txt"):
    assert d == "16" and len(cols) == int(n) == diag.pop(name)
assert not diag
spins = {}
for s in types:
    assert not P[s]
    name = k.label(s)
    top = K[s] - odd[s]
    assert top >= 0
    if top:
        spins["top", name] = (K[s], 0, top)
    if odd[s] or mixed[s]:
        spins["joint", name] = (K[s], mixed[s], K[s] + mixed[s] - rel[s])
    else:
        assert not rel[s]
for group, c in [
    ("K", K),
    ("P", P),
    ("odd", odd),
    ("tetrahedron", mixed),
    ("relation", rel),
]:
    print(
        group,
        sum(bool(c[s]) for s in types),
        "types",
        sum(c[s] for s in types),
        "copies",
    )
for tag in ["top", "joint"]:
    x = [t for (m, n), (_, _, t) in spins.items() if m == tag]
    print(tag, len(x), "tests", sum(x), "pivots")
for mode, name, a, b, t, *cols in rows("spin.txt"):
    tag = "joint" if mode == "six" else mode
    assert spins.pop((tag, name)) == (int(a), int(b), int(t))
    assert len(cols) == int(t)
assert not spins
