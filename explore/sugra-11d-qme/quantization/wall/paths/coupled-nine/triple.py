"""Three ordinary momenta with a single current and determinant exponent three."""

import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pure-nine"))
from exchange import X, Y
from relations import kernel, relation


def blocks(r):
    from relations import QB

    groups = {}
    for t in combinations(Y, r):
        for x in X:
            u = tuple(sorted(t + (x,)))
            w = [0] * 5
            for i in u:
                a, b, c = QB[i]
                w[a] -= 1
                w[b] += 1
                w[c] += 1
            groups.setdefault(tuple(w), []).append(u)
    return groups.values()


def rank(rows, prime):
    pivots = {}
    for row in rows:
        r = {k: v % prime for k, v in row.items() if v % prime}
        while r:
            k = min(r)
            z = r[k]
            if k not in pivots:
                inv = pow(z, -1, prime)
                pivots[k] = {i: inv * w % prime for i, w in r.items()}
                break
            for i, w in pivots[k].items():
                a = (r.get(i, 0) - z * w) % prime
                if a:
                    r[i] = a
                else:
                    r.pop(i, None)
    return len(pivots)


def check():
    triples = [t for g in blocks(2) for t in g]
    images = list(map(relation, triples))
    tests = []
    n = 0
    for g in blocks(3):
        for H in kernel(g):
            n += 1
            B = Counter()
            T = {v: Counter() for v in Y}
            for u, z in H:
                for a, b in relation(u).items():
                    B[a] += z * b
                for i, v in enumerate(u):
                    if v in T:
                        T[v][u[:i] + u[i + 1 :]] += (-1) ** i * z
            assert not any(B.values())
            for t in T.values():
                if not t:
                    continue
                A = Counter()
                for a, z in t.items():
                    for b, w in relation(a).items():
                        A[b] += w * z
                assert not any(A.values())
                tests.append(t)
    for prime in [1009, 1013]:
        a = rank(images, prime)
        b = rank(tests, prime)
        print(
            prime,
            "fields",
            len(X),
            len(Y),
            "relations",
            n,
            "tests",
            len(tests),
            "rank",
            a,
            b,
            "of",
            len(triples),
        )
        assert a + b == len(triples)


if __name__ == "__main__":
    assert __debug__
    check()
