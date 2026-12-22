"""One-vector candidate tests and exceptional colour multiplicities at length eighteen."""

from math import factorial, prod
from collections import Counter
import sys
from fractions import Fraction
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
wall = here.parent
sys.path[:0] = [str(here), str(wall), str(wall / "kernel")]
import cartan  # noqa: E402
import characters as k  # noqa: E402
from cubic import excluded, horizontal_strips, tests, trace_allowed  # noqa: E402
from straighten import corners, partitions, shear, transpose  # noqa: E402


def chi(s, d):
    return sum(x * (x + d - 2 * i) for i, x in enumerate(s, 1))


def subshapes(s, limit=7):
    if not s:
        yield ()
        return
    for i in range(min(s[0], limit) + 1):
        if not i:
            yield ()
            continue
        for z in subshapes(s[1:], i):
            yield (i,) + z


@cache
def possible(d, s):
    if d < 0:
        return False
    if trace_allowed(d, s):
        return True
    for t in horizontal_strips(s, 2):
        if len(t) > d:
            continue
        for x in subshapes(t):
            if not trace_allowed(d, x) or (sum(t) - sum(x)) % 2:
                continue
            if chi(s, d) == chi(x, d):
                return True
    for j in range(max(s, default=0) + 1):
        for t in horizontal_strips(s, j):
            if trace_allowed(d - 1, t):
                return True
            if j >= 3 and trace_allowed(d, t):
                return True
    return False


def candidate(c):
    for r in corners(c):
        if shear(r, 7):
            continue
        a = (transpose(r) + (0,) * 4)[:4]
        if a[0] > 7:
            return False
        s = tuple(7 - i for i in reversed(a) if i < 7)
        if not possible(sum(r) - sum(a) - 1, s):
            return False
    return True


def survivors():
    initial = {s for s in partitions(18) if candidate(s)}
    scalar = {
        s
        for s in partitions(18)
        if shear(s, 7) and not any(excluded(*test) for test in tests(s, 7))
    }
    cubic = {(a, 16 - a) + tail for a in range(8, 13) for tail in ((2,), (1, 1))}
    cubic.update(
        {
            (12, 3, 3),
            (12, 3, 2, 1),
            (12, 2, 2, 2),
            (10, 3, 1, 1, 1, 1, 1),
            (10, 2, 2, 1, 1, 1, 1),
            (11, 3, 1, 1, 1, 1),
        }
    )
    assert len(initial) == 49 and len(scalar) == 7 and len(cubic) == 16
    assert scalar | cubic <= initial and not scalar & cubic
    keep = initial - scalar - cubic
    assert len(keep) == 26
    print(
        "one-vector candidates",
        len(initial),
        "scalar comparison",
        len(scalar),
        "cubic exclusion",
        len(cubic),
        "additional colour tests",
        len(keep),
    )
    print(*[k.label(s) for s in sorted(keep, reverse=True)])
    return keep


def inside(c, shape):
    return len(c) <= len(shape) and all(a <= b for a, b in zip(c, shape))


def cyclic(keep):
    # Check absence even before taking diagonal adjoint coinvariants.
    for shape in k.odd | {(5, 5, 5), (8, 4, 4), (7, 5, 5), (15, 3), (18,)}:
        for n in range(sum(shape), 19):
            if n == 17:
                continue
            d = k.char(lambda p: k.schur_lie(shape, p), n)
            assert not any(inside(c, s) for c in d for s in keep), shape
    expected = {}
    for shape in [(6, 6), (10, 4)]:
        for n in range(sum(shape), 19):
            if n == 17:
                continue
            d = k.char(lambda p: k.extra(shape, p), n)
            for c, v in d.items():
                if any(inside(c, s) for s in keep):
                    expected[sum(shape), k.label(c)] = v
    diagonal = k.char(lambda p: sum(k.extra(s, p) for s in k.diag), 18)
    for c in keep:
        if diagonal[c]:
            expected[16, k.label(c)] = diagonal[c]
    for m in (12, 14, 16):
        a = [v for (j, _), v in expected.items() if j == m]
        print("cyclic initial length", m, "shapes", len(a), "copies", sum(a))
    for row in (here / "columns.txt").read_text().splitlines():
        m, name, num, *cols = row.split()
        assert len(cols) == int(num) == expected.pop((int(m), name))
    assert not expected


@cache
def metrics(p):
    z = prod(factorial(m) * i**m for i, m in Counter(p).items())
    return sum(
        Fraction(v, z) for s, v in k.power(p).items() if all(i % 2 == 0 for i in s)
    )


def start(shape, p):
    if sum(p) != sum(shape):
        return 0
    if not shape:
        return 1
    if shape == (8, 8):
        return k.double(p)
    return k.extra(shape, p)


def commuting(keep):
    expected = {}
    shapes = ((), (8,), (12,), (14,), (6, 6), (10, 4), (8, 8))
    for i, shape in enumerate(shapes):
        d = k.char(
            lambda p: sum(metrics(a) * start(shape, b) for a, b in k.split(p)), 18
        )
        for s in keep & k.even:
            if d[s]:
                expected[s, i] = d[s]
    assert len(keep & k.even) == 4
    cartan.verify(here / "cartan.txt", expected)


if __name__ == "__main__":
    keep = survivors()
    cyclic(keep)
    commuting(keep)
