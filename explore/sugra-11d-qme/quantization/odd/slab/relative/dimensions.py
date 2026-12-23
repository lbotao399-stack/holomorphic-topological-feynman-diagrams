"""Five-variable Weyl dimensions by relative degree and vector orders."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

q = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(q.parent / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, factor, mul, powers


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
        def jet(a, H=H):
            return add(mul(H[a + 1], dual(H[1])), H[a], -1)

        @cache
        def wedge(j, m, H=H):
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
        def slots(labels, H=H):
            if not labels:
                return H[0]
            m = labels.count(labels[0])
            return mul(wedge(labels[0], m), slots(labels[m:]))

        for l in range(-1, 10):
            v = add(mul(H[l + 2], E[2] if l % 2 else H[2]), mul(H[l + 3], H[1]), -1)
            if l % 2:
                v = add(v, H[l + 4])
            target = dual(mul(den, v))
            for m in range(11):
                for x in parts(16 - l, m, 1):
                    rank[l, m, x] += len(orbit) * sum(
                        a * b for a, b in zip(slots(x), target, strict=True)
                    )
    assert len(seen) * n == comb(n, 5)
    sums = Counter()
    for (l, m, x), val in sorted(rank.items()):
        u, v = divmod(val, (n - 1) * n**3)
        assert not v and u >= 0
        if u:
            print(f"{l + 2} {m} {''.join('0123456789ABCDEFGHIJ'[i] for i in x)} {u}")
            sums[l, m] += u
    for i in range(-1, 10):
        print(i + 2, [sums[i, m] for m in range(11)], file=sys.stderr)


table()
