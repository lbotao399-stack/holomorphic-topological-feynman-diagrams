"""Character comparison on possible integrated scalar types at exponent seven."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
wall = here.parent
sys.path[:0] = [str(wall), str(wall / "sixteen")]
import cubic  # noqa: E402
import verify as base  # noqa: E402
import fourth  # noqa: E402
import fifth  # noqa: E402

# Include all squarefree divisors through nineteen in the PBW formula.
@cache
def pbw(p):
    mu = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1, 7: -1, 10: 1, 11: -1,
          13: -1, 14: 1, 15: 1, 17: -1, 19: -1}
    t = Counter({0: F(1)})
    for r, k in Counter(p).items():
        assert 1 <= r <= 19
        b = {r // i: F(v, r) for i, v in mu.items() if r % i == 0}
        for i in range(k):
            b[0] = i
            out = Counter()
            for u, x in t.items():
                for v, y in b.items():
                    if y:
                        out[u + v] += x * y / (i + 1)
            t = out
    return t


fourth.pbw = fifth.pbw = base.pbw = pbw


def label(k):
    return "".join("0123456789abcdefghij"[i] for i in k)


def new(k, p):
    return sum(base.metric(x) * base.extra(k, y) for x, y in base.split(p))


def model(p):
    return base.src(p) + sum(
        base.metric(x)
        * (base.cyclic(18, y) + base.extra((8, 4, 4), y) + base.extra((15, 3), y))
        for x, y in base.split(p)
    )


def targets(q):
    shapes = [
        c for c in cubic.partitions(q) if cubic.shear(c, 7)
        and not any(cubic.excluded(*test) for test in cubic.tests(c, 7))
    ]
    assert all(c[0] >= 10 for c in shapes)
    actual = base.schur(lambda p: F(base.trace(p), base.denominator(p)), q)
    source = base.schur(model, q)
    extra = base.schur(lambda p: new((15, 3), p), q)
    for k in ((7, 5, 5), (8, 4, 4), (5, 5, 5)):
        assert all(k[0] + q - sum(k) < c[0] or (k == (8, 4, 4) and len(c) == 2) for c in shapes)
        assert set(shapes).isdisjoint(base.schur(lambda p: new(k, p), q))
    expected = {}
    print(q, "scalar support", len(shapes), "source, target, (15,3)")
    for c in shapes:
        n = actual.get(c, 0)
        assert source.get(c, 0) == n
        print(label(c), n, n, extra.get(c, 0))
        if n:
            expected[label(c)] = n, extra.get(c, 0)
    return expected


if __name__ == "__main__":
    expected = {**targets(18), **targets(19)}
    total = 0
    for row in (here / "columns.txt").read_text().splitlines():
        name, raw, marked, joined, *columns = row.split()
        n, plus = expected.pop(name)
        assert plus == int(name in ("f3", "g21", "f31", "f211"))
        assert n - plus == len(columns) == int(raw) + int(marked) + int(joined)
        total += n
    assert not expected
    print("required rank sum", total)
