"""Relations on the bracket maps of a triple and a distinguished fourth slot."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-six"))
from bracket import bracket

V = range(5)


def charge(q):
    a, b, c = q
    return (b == 4) + (c == 4) - (a == 4)


Q = sorted(
    [(a, b, c) for a in V for b in V for c in range(b, 5) if a != b or a != c],
    key=lambda q: -charge(q),
)
W = [charge(q) for q in Q]


@cache
def br(i, j):
    return bracket(Q[i], Q[j])


def tagged():
    for t in combinations(range(70), 3):
        z = sum(W[i] for i in t)
        for j in range(70):
            if W[j] + z < 5:
                break
            yield t + (j,)


def test(t):
    b = Counter()
    for i in range(3):
        x, y, z = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
        for c, w in br(y, z).items():
            b[0, c, x, t[3]] += w
        for c, w in br(x, t[3]).items():
            b[1, c, min(y, z), max(y, z)] += w if y < z else -w
    return b


def rels():
    T = list(tagged())
    T.sort(key=lambda t: sum(len(br(t[i], t[j])) for i, j in combinations(range(4), 2)))
    entries = {}

    for t in T:
        b = test(t)
        h = Counter({t: 1})
        while b:
            e = min(b)
            if e not in entries:
                entries[e] = b, h
                break
            y, x = entries[e]
            m, n = y[e], -b[e]
            g = gcd(m, n)
            m //= g
            n //= g

            def sub(a, b, m=m, n=n):
                o = {t: m * a[t] + n * b[t] for t in a.keys() | b.keys()}
                return Counter({t: z for t, z in o.items() if z})

            b, h = sub(b, y), sub(h, x)
        else:
            g = gcd(*h.values())
            yield [(t, u // g) for t, u in sorted(h.items())]


if not __debug__:
    raise RuntimeError("Enable assertions")
R = sorted([r for r in rels() if len(r) <= 7], key=len)
for r in R:
    c = Counter()
    h = sum(W[i] for i in r[0][0])
    for t, k in r:
        assert abs(k) <= 96 and sum(W[i] for i in t) == h
        for e, z in test(t).items():
            c[e] += z * k
    assert not any(c.values())
    print(len(r), h, *(v for t, k in r for v in (k, *t)))
