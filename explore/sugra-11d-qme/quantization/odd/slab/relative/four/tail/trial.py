"""Reproduce the finite trial sizes for the last primary subcomplex."""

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
def parts(n, length, start=1):
    if length == 0:
        return [()] if n == 0 else []
    return [
        (i,) + p
        for i in range(start, n // length + 1)
        for p in parts(n - i, length - 1, i)
    ]


@cache
def split(labels, k):
    res = set()
    for indices in combinations(range(len(labels)), k):
        res.add(
            (
                tuple(labels[i] for i in indices),
                tuple(x for i, x in enumerate(labels) if i not in indices),
            )
        )
    return sorted(res)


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
            if a < 0:
                return H[1 - a]
            return add(mul(H[a + 1], dual(H[1])), H[a], -1)

        @cache
        def wedge(a, m, H=H):
            if not m:
                return H[0]
            v = [0] * n
            for k in range(1, m + 1):
                t = [0] * n
                for i, j in enumerate(jet(a)):
                    t[i * k % n] += j
                v = add(v, mul(t, wedge(a, m - k)), 1 if k % 2 else -1)
            assert not any(c % m for c in v)
            return [c // m for c in v]

        @cache
        def slots(x, H=H):
            if not x:
                return H[0]
            m = x.count(x[0])
            return mul(wedge(x[0], m), slots(x[m:]))

        @cache
        def pair(x, m):
            v = [0] * n
            for a, b in split(x, m):
                v = add(v, mul(slots(a), slots(b)))
            return v

        @cache
        def residual(x, c, E=E, den=den):
            v = [0] * n
            for t in range(c + 1):
                s = [0] * n
                for a, b in split(x, t):
                    s = add(s, mul(slots(tuple(-i for i in a)), slots(b)))
                v = add(v, mul(E[c - t], s), (-1) ** t)
            return mul(den, v)

        for h in range(7, 10):
            for k, c, d, e in [(31, 2, 3, 4), (32, 1, 3, 5), (42, 0, 4, 5)]:
                m = k // 10 + k % 10
                if m > h:
                    continue
                for w in range(m, 15):
                    for marks in parts(w, m):
                        yy = tuple(-i for i in marks)
                        f = dual(add(pair(yy, d), pair(yy, e), -1))
                        for x in parts(14 - w, h - m):
                            rank[k, h, x, marks] += len(orbit) * sum(
                                a * b for a, b in zip(f, residual(x, c))
                            )
    assert len(seen) * n == comb(n, 5)

    def fmt(a):
        return "".join(format(i, "X") for i in a) or "-"

    for (k, h, x, y), t in sorted(rank.items()):
        v, b = divmod(t, (n - 1) * n**3)
        assert not b
        if v:
            print(k, h, fmt(x), fmt(y), v)


if __name__ == "__main__":
    table()
