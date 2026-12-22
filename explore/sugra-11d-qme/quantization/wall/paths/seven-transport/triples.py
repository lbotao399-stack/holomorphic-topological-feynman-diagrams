"""Integer bracket relations for the seven-vector triple contraction."""

import sys
from collections import Counter
from functools import cache
from itertools import chain, combinations
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-six"))
from bracket import bracket

V = range(5)
QB = [(a, b, c) for a in V for b in V for c in range(b, 5) if a != b or a != c]


def charge(t):
    a, b, c = t
    return (b == 4) + (c == 4) - (a == 4)


Y = [q for q in QB if charge(q) == 2]
Z = [q for q in QB if charge(q) != 2]


def tuples4():
    for k in (4, 3, 2):
        for x in combinations(Y, k):
            for y in combinations(Z, 4 - k):
                yield x + y


brack = cache(bracket)


def sub4(t):
    B = Counter()
    for i, j in combinations(range(4), 2):
        rest = tuple(t[r] for r in range(4) if r not in (i, j))
        z = (-1) ** (i + j + 1)
        for k, v in brack(t[i], t[j]).items():
            B[rest, k] += v * z
    return B


def allrels():
    entries = {}
    for t in tuples4():
        if sum(map(charge, t)) < 5:
            continue
        B = sub4(t)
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
R = [r for r in allrels() if len(r) <= 4 and all(abs(k) <= 32 for t, k in r)]
R.sort(key=lambda r: (len(r), -sum(map(charge, r[0][0]))))
print(len(R))
for r in R:
    b = Counter()
    for t, k in r:
        assert sum(map(charge, t)) == sum(map(charge, r[0][0]))
        for j, z in sub4(t).items():
            b[j] += z * k
    assert not any(b.values())
    print(
        len(r),
        sum(map(charge, r[0][0])),
        *(v for t, u in r for v in (u, *chain.from_iterable(t))),
    )
