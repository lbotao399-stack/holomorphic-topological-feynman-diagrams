"""Virtual multiplicities for an eighth-wall comparison with a single new relation."""

import os
import sys
from collections import Counter
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path[:0] = [str(wall / "support"), str(wall)]
import verify19 as old

import shear8
from two8 import excluded, point, two

spec = spec_from_file_location("trace_kernel", wall / "kernel" / "characters.py")
k = module_from_spec(spec)
spec.loader.exec_module(k)
base = old.base
old.fourth.pbw = old.fifth.pbw = base.pbw = k.pbw

new = ((13, 5), (12, 6), (11, 5, 2))
relations = ((7, 5, 5), (12, 6, 1))


def model(p):
    return (
        old.model(p)
        + sum(k.extra(t, p) for t in new)
        + k.cyclic(20, p)
        + sum(k.cyclic(8, x) * k.cyclic(12, y) for x, y in k.split(p))
        - sum(k.extra(t, p) for t in relations)
    )


def old_tests():
    scalar = {
        s
        for s in shear8.partitions(18)
        if old.cubic.shear(s, 7)
        and not any(old.cubic.excluded(*t) for t in old.cubic.tests(s, 7))
    }
    tests = {
        tuple(int(z, 36) for z in label)
        for label in (wall / "h1" / "replay.log").read_text().splitlines()[1].split()
    }
    assert len(scalar) == 7 and len(tests) == 26 and not scalar & tests
    return scalar | tests | set(new) | {(9, 6, 3)}


def main():
    assert __debug__
    for colour, corner in [((9, 6, 3), (8, 6, 3)), ((6, 4, 4, 4), (6, 4, 4, 3))]:
        assert corner in set(shear8.corners(colour))
        assert excluded(corner) and not two(colour)
        print("two-vector exclusion", colour, corner)
        for t in point(corner):
            assert not t[-1]
            print(*t)
    tested = old_tests()
    for q, support in [(18, two), (19, two), (20, shear8.one), (21, shear8.scalar)]:
        required = [s for s in shear8.partitions(q) if support(s)]
        src = Counter(base.schur(model, q))
        dst = Counter(
            base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), q)
        )
        assert all(0 <= src[s] <= dst[s] for s in required)
        if q == 18:
            assert all(src[s] == dst[s] for s in required)
            assert set(new) <= set(required)
            seen = tested
        if q == 19:
            seen = {s for s in shear8.partitions(q) if shear8.one(s)}
            assert len(seen) == 31
            seen.update({(14, 4, 1), (13, 5, 1), (12, 6, 1), (11, 7, 1), (10, 6, 3)})
        if q == 20:
            seen = {s for s in shear8.partitions(q) if shear8.scalar(s)}
            assert len(seen) == 15
        if q == 21:
            seen = set()
        rest = [s for s in required if s not in seen and src[s]]
        print(
            q,
            "types",
            len(required),
            "virtual",
            sum(src[s] for s in required),
            "actual",
            sum(dst[s] for s in required),
            "other positive blocks",
            len(rest),
            "copies",
            sum(src[s] for s in rest),
        )
        print(
            *(k.label(s) + "/" + str(src[s]) + "+" + str(dst[s] - src[s]) for s in rest)
        )


if __name__ == "__main__":
    main()
