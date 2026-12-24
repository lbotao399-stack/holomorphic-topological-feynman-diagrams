"""Strict marked-vector dimensions before and after the last Koszul relation."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

q = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(q.parent / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, factor, mul, powers


@cache
def parts(n, length, start):
    if length == 0:
        return [()] if n == 0 else []
    return [
        (i,) + p
        for i in range(start, n // length + 1)
        for p in parts(n - i, length - 1, i)
    ]


def accumulate(n, z, orbit, rank):
    den = factor(n, z)
    H = powers(n, 22, z)
    E = powers(n, 5, z, True)

    @cache
    def jet(a):
        return add(mul(H[a + 1], dual(H[1])), H[a], -1)

    @cache
    def wedge(j, m):
        if not m:
            return H[0]
        out = [0] * n
        for k in range(1, m + 1):
            a = [0] * n
            for index, w in enumerate(jet(j)):
                a[index * k % n] += w
            out = add(out, mul(a, wedge(j, m - k)), 1 if k % 2 else -1)
        assert all(x >= 0 and x % m == 0 for x in out)
        return [x // m for x in out]

    @cache
    def slots(labels):
        if not labels:
            return H[0]
        m = labels.count(labels[0])
        return mul(wedge(labels[0], m), slots(labels[m:]))

    for offset in range(2):
        v = E[4 + offset]
        target = dual(mul(den, v))
        for m in range(11):
            for x in parts(16 - offset, m, 1):
                rank[offset, m, x] += len(orbit) * sum(
                    a * b for a, b in zip(slots(x), target, strict=True)
                )


def table(n=19):
    seen = set()
    rank = Counter()
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(i * k % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
        accumulate(n, z, orbit, rank)
    assert len(seen) * n == comb(n, 5)
    sums = Counter()
    for (offset, m, x), val in sorted(rank.items()):
        u, v = divmod(val, (n - 1) * n**3)
        assert not v and u >= 0
        if u:
            sums[offset, m] += u
            if m in ((7, 8, 9) if not offset else (8, 9, 10)):
                print(
                    4 + offset, 0, m, "".join("0123456789ABCDEFG"[i] for i in x), "-", u
                )
    for m in range(11):
        print(m, sums[0, m], sums[1, m], sums[0, m] - sums[1, m], file=sys.stderr)


table()
