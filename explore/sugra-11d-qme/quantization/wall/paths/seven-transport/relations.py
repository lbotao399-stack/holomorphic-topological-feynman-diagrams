"""Integer relations for triple brackets into cubic times quadratic fields."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-six"))
from bracket import bracket

V = range(5)
QB = [(a, b, c) for a in V for b in V for c in range(b, 5) if a != b or a != c]
br = cache(bracket)


def triple(t):
    B = Counter()
    for i, j in combinations(range(3), 2):
        x = t[3 - i - j]
        z = (-1) ** (i + j + 1)
        for k, v in br(t[i], t[j]).items():
            B[x, k] += v * z
    return B


def relations():
    entries = {}
    T = list(combinations(range(len(QB)), 3))

    def width(t):
        return sum(len(br(QB[t[i]], QB[t[j]])) for i, j in combinations(range(3), 2))

    T.sort(key=width)
    for t in T:
        B = triple(tuple(QB[i] for i in t))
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
R = [r for r in relations() if len(r) <= 8 and all(abs(k) <= 100 for t, k in r)]
R.sort(key=len)
for r in R:
    b = Counter()
    for t, k in r:
        for j, z in triple(tuple(QB[i] for i in t)).items():
            b[j] += k * z
    assert not any(b.values())
    print(len(r), *(v for t, k in r for v in (k, *t)))
