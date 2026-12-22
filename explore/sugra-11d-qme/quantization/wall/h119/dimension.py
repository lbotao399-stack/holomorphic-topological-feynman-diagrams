"""Exceptional colour dimensions at nineteen letters on order-eight one-vector support."""

import os
import sys
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path[:0] = [str(wall / "support"), str(wall)]
import verify19 as previous

import shear8

base = previous.base


def main():
    assert __debug__
    one = [s for s in shear8.partitions(19) if shear8.one(s)]
    scalar = [
        s
        for s in shear8.partitions(19)
        if previous.cubic.shear(s, 7)
        and not any(
            previous.cubic.excluded(*test) for test in previous.cubic.tests(s, 7)
        )
    ]
    assert len(one) == 31 and len(scalar) == 18 and set(scalar) <= set(one)
    extra = [s for s in one if s not in scalar]
    assert min(s[0] for s in extra) == 12
    src = base.schur(previous.model, 19)
    dst = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), 19)
    for shape in ((13, 5), (12, 6), (11, 5, 2), (9, 6, 3)):
        assert not set(one).intersection(
            base.schur(lambda p, shape=shape: previous.new(shape, p), 19)
        )
    ranks = {}
    for s in one:
        assert src.get(s, 0) == dst.get(s, 0)
        if s in extra:
            ranks[previous.label(s)] = src[s]
    print(
        "one-vector", len(one), "previous scalar", len(scalar), "additional", len(extra)
    )
    print("copies", sum(src.get(s, 0) for s in one), "additional", sum(ranks.values()))
    for name, n in ranks.items():
        print(name, "source and target", n)
    for line in (here / "direct.txt").read_text().splitlines():
        name, a, b, *columns = line.split()
        assert ranks.pop(name) == int(a) + int(b) == len(columns)
    assert set(ranks) == {
        "e32",
        "e311",
        "d3111",
        "d222",
        "d2211",
        "d21111",
        "d111111",
        "c31111",
        "c22111",
        "c211111",
        "c1111111",
    }


if __name__ == "__main__":
    main()
