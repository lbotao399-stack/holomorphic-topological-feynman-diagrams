"""Verify all scalar dimensions and combine the overlapping length intervals."""

import sys
from collections import defaultdict
from pathlib import Path
from runpy import run_path

weights = run_path(str(Path(__file__).with_name("mixed-tail.py")))
dimensions = weights["dimensions"]
assert weights["maximum"](4, 4) == -16
last = (4 * 52 - 16 - 136) // 4
assert last == 14
assert dimensions(6, 0, 1)[2][13] == 19
expected = {
    (p, length): m
    for p in range(1, last + 1)
    for length, m in dimensions(6, 0, p)[1].items()
}
bounds = defaultdict(lambda: [0, 0])

lines = iter(Path(sys.argv[1]).read_text().splitlines())
for header in lines:
    tag, p, lo, hi, mode, side = header.split()
    assert tag == "run" and mode in ("leading", "linear")
    p, lo, hi, side = map(int, (p, lo, hi, side))
    t, q, a, b, c, i, o, free, x, y, gap = map(int, next(lines).split())
    assert (t, q) == (13, 5)
    assert i + o + free == b and x + y + gap == free
    assert side in (-1, 0, 1) and (side <= 0 or y == 0) and (side >= 0 or x == 0)
    dims = dimensions(6, 0, p)
    lengths = range(lo, hi + 1)
    assert [sum(v[l] for l in lengths) for v in dims] == [a, b, c]
    incoming = outgoing = 0
    for length in lengths:
        if (p, length) not in expected:
            continue
        tag, *row = next(lines).split()
        shift, m, u, v, remaining = map(int, row)
        assert tag == "level" and shift == length - p
        assert m == expected[p, length] and u + v + remaining == m
        incoming += u
        outgoing += v
        best = bounds[p, length]
        best[0] = max(best[0], u)
        best[1] = max(best[1], v)
    assert incoming == i + x and outgoing == o + y

assert bounds.keys() == expected.keys()
total = [0, 0, 0]
for p in range(1, last + 1):
    sums = [0, 0, 0]
    for (pole, length), m in sorted(expected.items()):
        if pole == p:
            u, v = bounds[p, length]
            assert u + v == m
            if p == 1:
                print("length", length, m, u, v)
            sums = [a + b for a, b in zip(sums, (m, u, v))]
    print("pole", p, *sums)
    total = [a + b for a, b in zip(total, sums)]
print("total", *total)
