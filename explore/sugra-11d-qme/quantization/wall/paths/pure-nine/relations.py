"""Small integral bracket relations on a vertical slice of the four-row frame."""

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
    [(i, j, k) for i in V for j in V for k in range(j, 5) if i != j or i != k],
    key=lambda x: -charge(x),
)
weights = tuple(map(charge, QB))


@cache
def br(i, j):
    return tuple(bracket(QB[i], QB[j]).items())


def relation(t):
    b = Counter()
    for i, j in combinations(range(len(t)), 2):
        d = (-1) ** (i + j + 1)
        rest = t[:i] + t[i + 1 : j] + t[j + 1 :]
        for k, w in br(t[i], t[j]):
            b[rest, k] += d * w
    return Counter({k: v for k, v in b.items() if v})


def domain(n, m, start=0):
    if n == 0:
        if m == 0:
            yield ()
        return
    for i in range(start, 71 - n):
        if weights[i] * n < m:
            break
        if weights[i] - (n - 1) > m:
            continue
        for t in domain(n - 1, m - weights[i], i + 1):
            yield (i,) + t


def blocks(n, h):
    groups = {}
    for t in domain(n, h):
        wt = [0] * 5
        length = 0
        for a in t:
            i, j, k = QB[a]
            wt[i] -= 1
            wt[j] += 1
            wt[k] += 1
        for i, j in combinations(t, 2):
            length += len(br(i, j))
        groups.setdefault(tuple(wt), []).append((length, t))
    for g in groups.values():
        yield [x for _, x in sorted(g)]


def kernel(T, cap=45):
    pivots = {}
    for t in T:
        B = relation(t)
        H = Counter({t: 1})
        while B:
            if len(B) > cap or len(H) > cap:
                break
            e = min(B)
            if e not in pivots:
                pivots[e] = (H, B)
                break
            K, D = pivots[e]
            m, n = D[e], -B[e]
            g = gcd(m, n)
            m //= g
            n //= g

            def change(A, C, m=m, n=n):
                x = {v: m * A[v] + n * C[v] for v in A.keys() | C.keys()}
                return Counter({v: w for v, w in x.items() if w})

            H, B = change(H, K), change(B, D)
        else:
            g = gcd(*H.values())
            yield sorted((t, x // g) for t, x in H.items())


def main(n, min_charge=None):
    if min_charge is None:
        min_charge = n
    for h in range(2 * n, min_charge - 1, -1):
        total = Counter()
        for group in blocks(n, h):
            total["inputs"] += len(group)
            for r in kernel(group):
                if len(r) > 24 or any(abs(z) > 100 for t, z in r):
                    continue
                b = Counter()
                for t, z in r:
                    assert sum(weights[i] for i in t) == h
                    for j, k in relation(t).items():
                        b[j] += k * z
                assert not any(b.values())
                print(len(r), h, *(v for t, z in r for v in (z, *t)))
                total["rows"] += 1
        print(n, h, total, file=sys.stderr, flush=True)


if __name__ == "__main__":
    assert __debug__
    n = int(sys.argv[1])
    assert n in (3, 4)
    main(n, int(sys.argv[2]) if len(sys.argv) == 3 else None)
