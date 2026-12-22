"""The scalar comparison at q=20 on the order-eight transport support."""

import os
import sys
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path[:0] = [str(wall / "support"), str(wall)]
import cubic  # noqa: E402
import verify19 as previous  # noqa: E402

spec = spec_from_file_location("trace_kernel", wall / "kernel" / "characters.py")
kernel = module_from_spec(spec)
spec.loader.exec_module(kernel)

base = previous.base
previous.fourth.pbw = previous.fifth.pbw = base.pbw = kernel.pbw


def label(s):
    return "".join("0123456789abcdefghijk"[i] for i in s)


def model(p):
    return (
        previous.model(p)
        + kernel.cyclic(20, p)
        + sum(kernel.cyclic(8, a) * kernel.cyclic(12, b) for a, b in base.split(p))
    )


def expanded(shape):
    return base.schur(lambda p: previous.new(shape, p), 20)


def main():
    names = [
        "k",
        "j1",
        "i2",
        "i11",
        "h3",
        "h21",
        "h111",
        "g31",
        "g22",
        "g211",
        "g1111",
        "f311",
        "f221",
        "f2111",
        "f11111",
    ]
    support = [c for c in cubic.partitions(20) if label(c) in names]
    assert len(support) == 15 and all(c[0] >= 15 for c in support)
    assert all(
        cubic.shear(c, 7) and not any(cubic.excluded(*x) for x in cubic.tests(c, 7))
        for c in support
    )
    target18 = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), 18)
    source18 = base.schur(previous.model, 18)
    assert target18[14, 4] == source18[14, 4] == 143
    target = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), 20)
    source = base.schur(model, 20)
    schur104 = expanded((10, 4))
    schur153 = expanded((15, 3))
    assert not set(support) & set(expanded((13, 5)))
    print("shape target model M(10,4) M(15,3)")
    expected = {}
    for c in support:
        n = target.get(c, 0)
        assert source.get(c, 0) == n
        if n:
            expected[label(c)] = n
        print(label(c), n, n, schur104.get(c, 0), schur153.get(c, 0))
    print("evaluation ranks required", sum(expected.values()))
    for row in (here / "columns.txt").read_text().splitlines():
        name, raw, marked, *cols = row.split()
        assert expected.pop(name) == int(raw) + int(marked) == len(cols)
    assert not expected


if __name__ == "__main__":
    main()
