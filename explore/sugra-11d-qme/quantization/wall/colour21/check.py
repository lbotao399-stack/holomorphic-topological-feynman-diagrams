"""Marked corner tests and diagonal actions on the remaining colour types."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path[:0] = [str(wall / "kernel"), str(wall)]
from characters import char, label, schur_lie

from shear8 import corners, one, partitions, scalar


def required(n):
    if n == 20:
        return {s for s in partitions(n) if one(s) and not scalar(s)}
    return {s for s in partitions(n) if scalar(s)} - {(21,), (20, 1), (19, 2)}


def main():
    assert __debug__
    tests = {(20, (10, 4)): {}, (21, (10, 4)): {}, (21, (14, 2)): {}}
    for line in (here / "corners.txt").read_text().splitlines():
        bit, r, L, n, name, m, *cols = line.split()
        tab = tests[int(n) + 1, (int(r) - int(L), int(L))]
        assert bit in {"0", "1"} and len(cols) == int(m) and name not in tab
        tab[name] = int(m)
    for (n, shape), tab in tests.items():
        mult = char(lambda p, shape=shape: schur_lie(shape, p), n - 1)
        S = required(n)
        assert len(S) == (57 if n == 20 else 39)
        assert all(any(mult[u] == tab.get(label(u), 0) for u in corners(s)) for s in S)
        assert all(tab.get(label(u), m) == m for u, m in mult.items())
        assert all(t in {label(u) for u in mult} for t in tab)
        print(
            n,
            *shape,
            len(S),
            "types",
            len(tab),
            "marked tests",
            sum(tab.values()),
            "pivots",
        )
    actors = char(lambda p: schur_lie((5, 5, 5), p[1:]) if p[0] == 1 else 0, 21)
    d = {label(s): actors[s] for s in required(21) if actors[s]}
    print(21, 5, 5, 5, len(d), "direct tests", sum(d.values()), "pivots")
    for line in (here / "actor.txt").read_text().splitlines():
        name, m, *cols = line.split()
        assert len(cols) == int(m) == d.pop(name)
    assert not d


if __name__ == "__main__":
    main()
