"""Strict marked-vector dimensions before and after the last Koszul relation."""

from collections import Counter
from itertools import combinations
from functools import cache
from math import comb
from pathlib import Path
import sys

q = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(q.parent / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, mul, factor, powers


@cache
def parts(n, l, start):
    if l == 0:
        return [()] if n == 0 else []
    return [(i,) + p for i in range(start, n // l + 1) for p in parts(n - i, l - 1, i)]


def table(n=19):
    seen = set()
    rank = Counter()
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(i * k % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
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
                for l, w in enumerate(jet(j)):
                    a[l * k % n] += w
                out = add(out, mul(a, wedge(j, m - k)), 1 if k % 2 else -1)
            assert all(x >= 0 and x % m == 0 for x in out)
            return [x // m for x in out]

        @cache
        def slots(labels):
            if not labels:
                return H[0]
            m = labels.count(labels[0])
            return mul(wedge(labels[0], m), slots(labels[m:]))

        for l in range(0, 2):
            v = E[4 + l]
            target = dual(mul(den, v))
            for m in range(0, 11):
                for x in parts(16 - l, m, 1):
                    rank[l, m, x] += len(orbit) * sum(
                        a * b for a, b in zip(slots(x), target)
                    )
    assert len(seen) * n == comb(n, 5)
    sums = Counter()
    for (l, m, x), val in sorted(rank.items()):
        u, v = divmod(val, (n - 1) * n**3)
        assert not v and u >= 0
        if u:
            sums[l, m] += u
    for m in range(11):
        print(m, sums[0, m], sums[1, m], sums[0, m] - sums[1, m])


table()
