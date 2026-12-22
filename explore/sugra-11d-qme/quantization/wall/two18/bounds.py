"""Colour multiplicities on the remaining two-vector support at eighteen."""

import os
import sys
from collections import Counter
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "old18"))
import counts as previous


def load(name):
    spec = spec_from_file_location(name, wall / name / "check.py")
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


k = previous.k
cyc = load("cyclic19")
# The old wall and the exceptional character modules share a basename.
# Imports inside verify19 use the latter, the existing objects keep theirs.
sys.modules.pop("characters", None)
m = load("minimal")


def read(name):
    for row in (here / name).read_text().splitlines():
        yield row.split()


def cases():
    support = [s for s in m.shear8.partitions(18) if m.two(s)]
    src = Counter(m.base.schur(m.model, 18))
    dst = Counter(
        m.base.schur(lambda p: Fraction(m.base.trace(p), m.base.denominator(p)), 18)
    )
    assert all(src[s] == dst[s] >= 0 for s in support)
    old = m.old_tests()
    remaining = [s for s in support if src[s] and s not in old]
    for types in [support, remaining]:
        print("two-vector types", len(types), "copies", sum(src[s] for s in types))
    assert len(support) == 82 and sum(src[s] for s in support) == 639354
    assert len(remaining) == 48 and sum(src[s] for s in remaining) == 608184
    return remaining


def compare(types):
    for shape in [(8, 4, 4), (5, 5, 5)]:
        x = k.char(
            lambda p, shape=shape: sum(
                previous.previous_metric(r) * k.extra(shape, t)
                for r, t in k.split(p)
                if r and sum(t) >= sum(shape)
            ),
            18,
        )
        assert not set(x).intersection(types)
    for shape in [(7, 5, 5), (15, 3)]:
        assert not set(
            k.char(lambda p, shape=shape: k.extra(shape, p), 18)
        ).intersection(types)
    assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
    assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
    first = k.char(previous.first, 18)
    kernel = k.char(k.model, 18)
    independent = k.char(k.coefficients, 18)
    odd = k.char(lambda p: sum(k.extra(t, p) for t in k.odd), 18)
    tetra = k.char(lambda p: k.extra((8, 4, 4), p), 18)
    triple = k.char(lambda p: k.extra((5, 5, 5), p), 18)
    assert Counter(x[0] for x in read("first.txt")) == Counter(
        {k.label(s): first[s] for s in types if first[s]}
    )
    spine = {}
    three = {}
    print("type first K P odd top tetrahedron three-row")
    for s in types:
        name = k.label(s)
        top = kernel[s] - independent[s] - odd[s]
        assert top >= 0
        if name == "9711":
            assert top == odd[s] == tetra[s] == 0 and kernel[s] == independent[s] == 2
        if top:
            spine["top", name] = kernel[s], 0, top
        if odd[s] or tetra[s]:
            spine["joint", name] = kernel[s], tetra[s], kernel[s] + tetra[s]
        if triple[s]:
            three[name] = triple[s]
        print(
            name, first[s], kernel[s], independent[s], odd[s], top, tetra[s], triple[s]
        )
    for tag, name, u, v, t, *columns in read("spin.txt"):
        assert (int(u), int(v), int(t)) == spine.pop((tag, name)) and len(
            columns
        ) == int(t)
    assert not spine
    for name, t, *columns in read("three.txt"):
        assert len(columns) == int(t) == three.pop(name)
    assert not three


def projections(types):
    cyc.targets = types
    expected = {(d, s): n for d, s, n in cyc.expected()}
    for d in [12, 14, 16]:
        for internal in [True, False]:
            rows = [
                n
                for (j, s), n in expected.items()
                if j == d and internal == (sum(int(x, 36) for x in s) < 18)
            ]
            if rows:
                print(
                    "cyclic",
                    d,
                    ("internal" if internal else "external"),
                    "types",
                    len(rows),
                    "copies",
                    sum(rows),
                )
    for d, s, n, *columns in read("diag.txt"):
        assert int(d) == 16 and len(columns) == int(n) == expected.pop((int(d), s))
    for d, s, n, a, b, g, h, c, u, v, *columns in read("grid.txt"):
        assert int(d) in (12, 14)
        assert len(columns) == int(n) == expected.pop((int(d), s))
        assert int(d) != 14 or not int(h) or sum(int(x, 36) for x in s) == 18
    assert not expected


if __name__ == "__main__":
    assert __debug__
    shapes = cases()
    compare(shapes)
    projections(shapes)
