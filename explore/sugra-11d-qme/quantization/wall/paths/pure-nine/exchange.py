"""Top two-cubic exchange on three momentum rows."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from relations import QB, br

Y = [i for i, (a, b, c) in enumerate(QB) if a < 3 <= b]
X = [i for i, (a, b, c) in enumerate(QB) if (b >= 3) + (c >= 3) - (a >= 3) == 1]
assert len(Y) == 9


@cache
def action(x, y):
    terms = br(x, y)
    assert all(a < 3 <= b for (a, b, c, d), z in terms)
    return tuple((a * 4 + (b + c + d - 9), z) for (a, b, c, d), z in terms)


def check(k, prime):
    pivots = {}
    N = 78 * comb(9, k - 2)
    cols = {
        (a, b, Z): i
        for i, (a, b, Z) in enumerate(
            (a, b, Z)
            for a in range(12)
            for b in range(a, 12)
            for Z in combinations(Y, k - 2)
        )
    }

    def add(r):
        while r:
            j = min(r)
            if j not in pivots:
                inv = pow(r[j], -1, prime)
                pivots[j] = {u: v * inv % prime for u, v in r.items()}
                return
            s = pivots[j]
            z = r[j]
            for u, v in s.items():
                t = (r.get(u, 0) - v * z) % prime
                if t:
                    r[u] = t
                else:
                    r.pop(u, None)

    for t in combinations(Y, k):
        for x, y in combinations(X, 2):
            r = Counter()
            for i in range(k):
                for j in range(k):
                    if i == j:
                        continue
                    s = (-1) ** (i + j + (i < j))
                    Z = (
                        t[: min(i, j)]
                        + t[min(i, j) + 1 : max(i, j)]
                        + t[max(i, j) + 1 :]
                    )
                    for a, m in action(x, t[i]):
                        for b, n in action(y, t[j]):
                            r[cols[min(a, b), max(a, b), Z]] += m * n * s
            add({j: z % prime for j, z in r.items() if z % prime})
        if len(pivots) == N:
            break
    assert len(pivots) == N
    print("exchange", k, prime, len(pivots), "of", N)


if __name__ == "__main__":
    assert __debug__
    for k in (3, 4):
        for p in (1009, 1013):
            check(k, p)
