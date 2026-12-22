"""Exact five-quadratic bracket relations with at least six fifth covectors."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-six"))
from bracket import bracket

V = range(5)


def charge(t):
    a, b, c = t
    return (b == 4) + (c == 4) - (a == 4)


QB = sorted(
    [(a, b, c) for a in V for b in V for c in range(b, 5) if a != b or a != c],
    key=lambda q: -charge(q),
)
W = [charge(t) for t in QB]


@cache
def br(i, j):
    return bracket(QB[i], QB[j])


def five():
    for k in (4, 3, 2):
        for x in combinations(range(4), k):
            for y in combinations(range(4, 70), 5 - k):
                t = x + y
                if sum(W[i] for i in t) >= 6:
                    yield t


def test(t):
    B = Counter()
    for i, j in combinations(range(5), 2):
        z = (-1) ** (i + j + 1)
        h = tuple(t[k] for k in range(5) if k != i and k != j)
        for e, v in br(t[i], t[j]).items():
            B[h, e] += v * z
    return B


def relations():
    entries = {}
    T = list(five())

    def width(t):
        return sum(len(br(t[i], t[j])) for i, j in combinations(range(5), 2))

    T.sort(key=width)
    for t in T:
        B = test(t)
        H = Counter({t: 1})
        while B:
            e = min(B)
            if e not in entries:
                entries[e] = (H, B)
                break
            K, D = entries[e]
            m, n = D[e], -B[e]
            g = gcd(m, n)
            m //= g
            n //= g

            def change(H, K, m=m, n=n):
                o = {x: m * H[x] + n * K[x] for x in H.keys() | K.keys()}
                return Counter({x: u for x, u in o.items() if u})

            H, B = change(H, K), change(B, D)
        else:
            g = gcd(*H.values())
            yield [(t, u // g) for t, u in sorted(H.items())]


if not __debug__:
    raise RuntimeError("Enable assertions")
R = [r for r in relations() if len(r) <= 23 and max(abs(k) for t, k in r) <= 72]
R.sort(key=len)
assert len(R) == 5157
for r in R:
    g = sum(W[i] for i in r[0][0])
    c = Counter()
    for t, k in r:
        assert sum(W[i] for i in t) == g
        for e, z in test(t).items():
            c[e] += k * z
    assert not any(c.values())
    print(len(r), g, *(v for t, k in r for v in (k, *t)))
