"""Exact comparison at length seventeen in every symmetric group type."""

import os
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(Path(os.environ.get("WALL_SIXTEEN", here.parent / "sixteen"))))
import verify as base  # noqa: E402
import fifth  # noqa: E402
import fourth  # noqa: E402

original = fourth.pbw


def pbw(p):
    # The lookup in fourth.py ends at 15. The only additional squarefree
    # divisor required in total length 17 is 17 itself.
    if p == (17,):
        return Counter({17: Fraction(1, 17), 1: Fraction(-1, 17)})
    return original(p)


fourth.pbw = fifth.pbw = base.pbw = pbw


def counts():
    for shape, stem in (
        ((6, 6), "rows17"),
        ((10, 4), "pair17"),
        ((5, 5, 5), "three17"),
    ):
        d = base.schur(lambda p, shape=shape: base.extra(shape, p), 17)
        expect = {base.label(k): v for k, v in d.items()}
        for row in (here / (stem + ".txt")).read_text().splitlines():
            name, need, *columns = row.split()
            if shape == (6, 6):
                compress, triple, *columns = columns
                assert {compress, triple} <= {"0", "1"}
            assert len(columns) == int(need) == expect.pop(name)
        assert not expect
        print(shape, "shapes", len(d), "copies", sum(d.values()))
    children = base.schur(lambda p: base.extra((8, 4, 4), p), 17)
    gap = base.schur(base.diff, 17)
    assert len(children) == 9
    assert set(children.values()) == {1}
    assert children.pop((7, 5, 5)) == 1
    assert children == gap
    identity = (1,) * 17
    print("previous model", base.src(identity) * base.denominator(identity))
    print("actual", base.trace(identity))
    print("additional", base.diff(identity) * base.denominator(identity), sorted(gap))
    double = base.schur(base.sym_octics, 17)
    assert double == {
        (16 - b, b, 1) if d == 0 else (15 - b, b, 1, 1): 1
        for b in range(1, 8)
        for d in range(2)
    }
    print("double octic shapes", len(double))


if __name__ == "__main__":
    counts()
