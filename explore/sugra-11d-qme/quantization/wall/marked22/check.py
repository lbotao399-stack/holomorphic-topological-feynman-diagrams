"""Check marked corner coverage for the three- and four-row action tests."""

import sys
from collections import defaultdict
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here.parent / "kernel"), str(here.parent)]
from characters import char, schur_lie

from shear8 import corners, one, scalar
from straighten import partitions

rows = defaultdict(dict)


def parse(s):
    return tuple(int(i, 36) for i in s)


for line in (here / "columns.txt").read_text().splitlines():
    src, n, t, m, *cols = line.split()
    u = parse(t)
    assert sum(u) == int(n) and len(cols) == int(m) > 0
    d = rows[int(n) + 1, parse(src)]
    assert u not in d
    d[u] = len(cols)
for q, test, t in [
    (21, one, (5, 5, 5)),
    (22, scalar, (5, 5, 5)),
    (22, scalar, (8, 4, 4)),
    (21, one, (6, 4, 4, 4)),
    (22, scalar, (6, 4, 4, 4)),
]:
    d = rows.pop((q, t), {})
    source = char(lambda p, t=t: schur_lie(t, p), q - 1)
    assert all(source[u] == m for u, m in d.items())
    blocks = copies = 0
    for v in partitions(q):
        if test(v):
            b = list(corners(v))
            n = sum(source[u] for u in b)
            if n:
                assert any(not source[u] or u in d for u in b)
                blocks += 1
                copies += n
    print(
        q,
        t,
        "action types",
        blocks,
        "copies",
        copies,
        "marked types",
        len(d),
        "columns",
        sum(d.values()),
    )
assert not rows

from two8 import two

for q, test in [(20, two), (21, one), (22, scalar)]:
    a = [v for v in partitions(q) if test(v)]
    assert max(map(len, a)) <= 8
    print(q, "support", len(a), "maximum height", max(map(len, a)))
