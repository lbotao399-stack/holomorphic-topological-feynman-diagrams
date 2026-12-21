"""Ordinary GL(5) characters of the positive closed jet modules, before diagram transposition."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb


def key(v):
    return sum(16**i * t for i, t in enumerate(v))


def forms(h):
    return Counter(sum(16**i for i in c) for c in combinations(range(5), h))


def jets(r, n):
    # Hook (d+1,1^{r-1}) at extra derivative count d. Width >3 never contributes.
    caps = 15 - r * n
    out = {(0, 0): Counter({0: 1})}
    for d in range(min(caps, 2) + 1):
        for v in combinations_with_replacement(range(5), r + d):
            m = comb(len(set(v)) - 1, r - 1)
            if not m:
                continue
            p = sum(16**i for i in v)
            for j in range(n - 1, -1, -1):
                for l in range(caps + 1):
                    if (j, l) not in out:
                        continue
                    u = out[j, l]
                    for a in range(1, n - j + 1):
                        z = l + d * a
                        if z > caps:
                            break
                        mul = comb(m + a - 1, a) if r == 2 else comb(m, a)
                        if not mul:
                            break
                        q = p * a
                        t = out.setdefault((j + a, z), Counter())
                        for x, k in u.items():
                            if (x + q) & 0x88888 == 0:
                                t[x + q] += k * mul
    return [out.get((n, l), Counter()) for l in range(caps + 1)]


def multiply(a, b):
    w = Counter()
    for x, s in a.items():
        for y, t in b.items():
            if (x + y) & 0x88888 == 0:
                w[x + y] += s * t
    return w


def det3(w):
    v = 0
    for p in permutations(range(5)):
        z = [3 + p[i] - i for i in range(5)]
        if min(z) < 0:
            continue
        s = (-1) ** sum(a > b for a, b in combinations(p, 2))
        v += s * w[key(z)]
    return v


def count():
    rj = {n: jets(2, n) for n in [0, 2, 4, 6]}
    mj = {n: jets(4, n) for n in range(4)}
    ans = {}
    for n, r in rj.items():
        for m, b in mj.items():
            d = 15 - 2 * n - 4 * m
            if d < 0:
                continue
            out = []
            for h in range(6):
                v = 0
                for i in range(d - h + 1):
                    if r[i] and b[d - h - i]:
                        v += det3(multiply(multiply(r[i], b[d - h - i]), forms(h)))
                out.append(v)
            x = sum((-1) ** h * t for h, t in enumerate(out))
            assert x >= 0
            if x:
                ans[n, m] = x
            print(n, m, out, x)
    assert ans == {(0, 3): 1, (2, 2): 2, (4, 1): 1}


if __name__ == "__main__":
    count()
