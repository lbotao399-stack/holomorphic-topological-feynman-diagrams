"""First brackets at the remaining two-vector support on nineteen letters."""

import os
import sys
from collections import Counter
from itertools import zip_longest
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "old18"))
import counts as previous

from shear8 import one, partitions, scalar
from two8 import two

k = previous.k


def shapes():
    old = {(14, 4, 1), (13, 5, 1), (12, 6, 1), (11, 7, 1), (10, 6, 3)}
    return {s for s in partitions(19) if two(s) and not one(s) and s not in old}


def deleted(a):
    for i, t in enumerate(a):
        if i + 1 < len(a) and a[i + 1] == t:
            continue
        yield tuple(v - (i == j) for j, v in enumerate(a) if v > (i == j))


def vertical(a, b):
    return all(i - j in (0, 1) for i, j in zip_longest(a, b, fillvalue=0))


def verify_paths(types):
    shape = (11, 5, 2)
    tetra = k.char(lambda p: k.extra(shape, p), 19)
    good = {(11, 4, 1), (11, 3, 2), (10, 5, 1), (10, 4, 2), (9, 5, 2)}
    d = Counter()
    for s in sorted(types, reverse=True):
        if not tetra[s]:
            continue
        paths = [
            (m, u)
            for m in deleted(shape)
            if vertical(s, m)
            for u in deleted(m)
            if vertical(s, u) and u in good
        ]
        assert paths
        if tetra[s] == 2:
            assert s == (11, 5, 2, 1)
            assert ((10, 5, 2), (10, 5, 1)) in paths
            assert ((11, 4, 2), (11, 4, 1)) in paths
            assert ((10, 5, 2), (11, 4, 1)) not in paths
            assert ((11, 4, 2), (10, 5, 1)) not in paths
        else:
            assert tetra[s] == 1
        d[s] = tetra[s]
        print(
            "tetrahedron",
            k.label(s),
            tetra[s],
            *(k.label(m) + "/" + k.label(u) for m, u in paths),
        )
    assert len(d) == 14 and sum(d.values()) == 15


def regular(types):
    assert all(
        not k.char(lambda p, x=x: k.extra(x, p), 19).keys() & types
        for x in [(15, 3), (12, 6, 1)]
    )

    def multiplicities(p):
        return previous.first(p) + k.extra((13, 5), p) + k.extra((12, 6), p)

    d = k.char(multiplicities, 19)

    def excluded(p):
        return sum(
            previous.h1.metrics(a) * previous.bracket((8, 4, 4), b)
            + previous.bracket((2,), a) * previous.start((8, 4, 4), b)
            for a, b in k.split(p)
        )

    old = k.char(excluded, 19)
    print("removed mixed tetrahedron times metric", sum(old[s] for s in types))
    expected = {k.label(s): d[s] - old[s] for s in types if d[s] != old[s]}
    assert len(expected) == 87 and sum(expected.values()) == 986
    print("other sectors", len(expected), "types", sum(expected.values()), "copies")
    for line in (here / "columns.txt").read_text().splitlines():
        name, t, *cols = line.split()
        assert len(cols) == int(t) == expected.pop(name)
    assert not expected


def omitted():
    for q, criterion in ((18, two), (19, one), (20, scalar)):
        d = k.char(
            lambda p: sum(
                previous.previous_metric(a) * k.extra((8, 4, 4), b)
                for a, b in k.split(p)
                if a and sum(b) >= 16
            ),
            q,
        )
        kept = {s for s in partitions(q) if criterion(s)}
        assert not d.keys() & kept
        print(
            q, "mixed tetrahedron times metrics", len(kept), "types tested, zero copies"
        )


if __name__ == "__main__":
    assert __debug__
    s = shapes()
    print(len(s), "other two-vector types")
    verify_paths(s)
    regular(s)
    omitted()
