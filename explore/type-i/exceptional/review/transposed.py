"""Transposed GL(4) characters of the closed currents and total derivative resolution."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb


def key(v):
    return sum(32**i * t for i, t in enumerate(v))


def forms(h):
    return Counter(
        sum(32**i for i in c) for c in combinations_with_replacement(range(4), h)
    )


def jets(r, n):
    # Transposed hook (r,1^d), parity d + r/2 - 1.
    caps = 20 - r * n
    out = {(0, 0): Counter({0: 1})}
    for d in range(min(caps, 3) + 1):
        for v in combinations_with_replacement(range(4), r + d):
            m = comb(len(set(v)) - 1, d)
            if not m:
                continue
            p = sum(32**i for i in v)
            for j in range(n - 1, -1, -1):
                for l in range(caps + 1):
                    if (j, l) not in out:
                        continue
                    u = out[j, l]
                    for a in range(1, n - j + 1):
                        z = l + d * a
                        if z > caps:
                            break
                        mul = (
                            comb(m + a - 1, a)
                            if (d + r // 2 - 1) % 2 == 0
                            else comb(m, a)
                        )
                        if not mul:
                            break
                        q = p * a
                        t = out.setdefault((j + a, z), Counter())
                        for x, k in u.items():
                            if (x + q) & 0x84210 == 0:
                                t[x + q] += k * mul
    return [out.get((n, l), Counter()) for l in range(caps + 1)]


def multiply(a, b):
    w = Counter()
    for x, s in a.items():
        for y, t in b.items():
            if (x + y) & 0x84210 == 0:
                w[x + y] += s * t
    return w


def det4(w):
    v = 0
    for p in permutations(range(4)):
        z = [5 + p[i] - i for i in range(4)]
        if min(z) < 0:
            continue
        s = (-1) ** sum(a > b for a, b in combinations(p, 2))
        v += s * w[key(z)]
    return v


def count():
    rj = {n: jets(2, n) for n in [0, 4, 6]}
    mj = {n: jets(4, n) for n in [0, 1, 4]}
    ans = {}
    for n, r in rj.items():
        for m, b in mj.items():
            d = 20 - 2 * n - 4 * m
            if 2 * n + 3 * m not in (11, 12):
                continue
            out = []
            for h in range(6):
                v = 0
                for i in range(d - h + 1):
                    if r[i] and b[d - h - i]:
                        v += det4(multiply(multiply(r[i], b[d - h - i]), forms(h)))
                out.append(v)
            x = sum((-1) ** h * t for h, t in enumerate(out))
            assert x >= 0
            if x:
                ans[n, m] = x
            print(n, m, out, x)
    assert ans == {(4, 1): 1, (6, 0): 5}


if __name__ == "__main__":
    count()
