"""Three reflection-symmetric Z5 tensors, with any partition of the charge labels."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, lcm
import json
from flint import fmpq as Q, fmpz_poly
from one_square import g, m, Matrix, P

indices = (111, 129, 150)
partitions = (
    ((0, 1, 2),),
    ((0,), (1, 2)),
    ((1,), (0, 2)),
    ((2,), (0, 1)),
    ((0,), (1,), (2,)),
)


def split(d):
    (M,) = g.pencil(d)
    V = [[[p(1, -1, -1), p(1, 0, 0), p(0, 1, -1)] for p in e] for e in M]
    A, B, C = tuple([[r[j] for r in e] for e in V] for j in range(3))

    def rank(X):
        return Matrix(X).rank()

    assert rank(A) == rank(C) == 2 and rank(B) == 3
    assert rank([a + b + c for a, b, c in zip(A, B, C)]) == 5
    assert rank([b + c for b, c in zip(B, C)]) == 3
    assert [
        rank([rows[k] for k in S])
        for rows, S in [(A, (0, 1)), ([b + c for b, c in zip(B, C)], (0, 1, 3))]
    ] == [2, 3]
    H = [[P([v, w]) for v, w in zip(B[k], C[k])] for k in (0, 1, 3)]
    f = P([])
    for J in combinations(range(4), 3):
        f = f.gcd(m.cofactor([[e[j] for j in J] for e in H]))
    assert f == P([1])
    Y = H + [[P([v]) for v in A[k]] for k in (0, 1)]
    z = P([])
    degrees = []
    for S in combinations(Y, 4):
        p = m.cofactor(S)
        z = z.gcd(p)
        degrees.append(p.degree())
    assert z == P([1]) and max(degrees) >= 2
    assert rank([A[k] for k in (0, 1)] + [C[k] for k in (0, 1, 3)]) == 4
    assert rank([A[k] for k in (0, 1)] + [B[k] for k in (0, 1, 3)]) == 4
    return dict(ranks=[rank(A), rank(B), rank(C)], degrees=degrees)


def vector(p):
    return tuple(g.coords([p]))


def polynomial(M):
    f = m.cofactor(M)
    if not f:
        return None
    D = lcm(*(int(t.q) for t in f))
    c = [int(t * D) for t in f]
    k = gcd(*c) * (1 if c[-1] > 0 else -1)
    return tuple(t // k for t in c)


@cache
def factors(v):
    if v is None:
        return None
    p = fmpz_poly(list(v))
    return frozenset(tuple(map(int, h)) for h, n in p.factor()[1]) | (
        {()} if len(v) < 4 else set()
    )


def combine(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return a & b


def data(docs):
    M = g.pencil(*docs)
    raw = [
        (j, k, [P([x, y]) for x, y in zip(*[vector(w) for w in e])])
        for j, G in enumerate(M)
        for k, e in enumerate(G)
    ]
    local = {}
    for t in combinations(raw, 3):
        group = sum(1 << i for i in {a for a, b, c in t})
        labels = sum(1 << j for j in {b for a, b, c in t})
        if local.get((group, labels)) == frozenset():
            continue
        p = polynomial([c for a, b, c in t])
        local[group, labels] = combine(local.get((group, labels)), factors(p))
    return local


def solve(local, part, ok, fields):
    group = [sum(1 << i for i in U) for U in part]
    tests = {}
    residual = {0: None}
    for (g, n), p in local.items():
        if any(g & v == g for v in group):
            tests[n] = combine(tests.get(n), p)
    counts = Counter()
    first = {}
    escapes = Counter()

    def count(k, kind):
        mask = k.bit_count()
        counts[kind, mask] += 1
        first.setdefault((kind, mask), [j for j in range(16) if k >> j & 1])

    def summary(kind):
        T = [counts[kind, n] for n in range(17)]
        n = next(i for i, c in enumerate(T) if c)
        return dict(size=n, minimum=T[n], labels=first[kind, n], counts=T)

    for k in range(1, 1 << 16):
        cur = tests.get(k)
        bits = k
        while bits and cur != frozenset():
            b = bits & -bits
            cur = combine(cur, residual[k - b])
            bits -= b
        residual[k] = cur
        if cur is None or any(len(v) <= 2 for v in cur):
            continue
        for v in cur:
            fields.add(v)
            assert len(cur) == 1 and len(v) in (3, 4)
            escapes[v, k.bit_count()] += 1
        count(k, "Q")
        if ok[k]:
            count(k, "Q_pad")
        if not cur or all(len(v) == 3 and v[1] ** 2 - 4 * v[0] * v[2] < 0 for v in cur):
            count(k, "R")
            if ok[k]:
                count(k, "R_pad")
        if not cur:
            count(k, "C")
            if ok[k]:
                count(k, "C_pad")
    return dict(
        groups=[[indices[i] for i in v] for v in part],
        losses=[[list(map(str, v)), n, t] for (v, n), t in sorted(escapes.items())],
        **{tag: summary(tag) for tag in ("Q", "R", "C", "Q_pad", "R_pad", "C_pad")}
    )


def run():
    docs = [g.load(i) for i in indices]
    own = split(docs[0])
    local = data(docs)
    ok = [
        all(g.separate(i, {j for j in range(16) if b >> j & 1}) for i in indices)
        for b in range(65536)
    ]
    fields = set()
    supports = [solve(local, T, ok, fields) for T in partitions]
    assert len(fields) == 35 and sum(len(e) == 4 for e in fields) == 19
    discs = [int(fmpz_poly(list(v)).discriminant()) for v in sorted(fields)]
    assert min(discs) > 0
    assert all(v["Q_pad"] == v["C_pad"] == supports[0]["Q_pad"] for v in supports)
    return dict(
        primes=g.products(discs),
        index=111,
        first=own,
        profiles=supports,
        polynomials=[list(map(str, e)) for e in sorted(fields)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
