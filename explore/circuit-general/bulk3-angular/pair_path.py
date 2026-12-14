"""Fixed original labels on two V7_2 graphs with independent directions."""

from collections import Counter
from itertools import combinations
from math import lcm
from flint import fmpz_poly
from one_square import g, m, Matrix, chart
from direct_means import coefficients, table
from directions181 import basis, rows, types
import json


def joint(doc, other):
    # Discard the bare line of 181 only in the responses of 182.
    (Y,) = g.pencil(dict(bare=doc["bare"], currents=other["currents"]))
    _, U = basis(doc)
    T = (0, 1, 3, 4, 7, 12)
    assert types(rows([U[j] for j in T]), []) == "all"
    quartics = [m.cofactor([Y[j] for j in k]) for k in combinations(T, 4)]
    assert coefficients(quartics, 4).rank() == 15
    return dict(labels=T, rank=15), Y


def field(X, discs):
    # Affine multiplication tables in all monomials of degree at most d-1.
    d = len(X) - 1
    assert d in (3, 4) and all(len(row) == d for row in X)
    polys = [m.cofactor(list(T)) for T in combinations(X, d)]
    powers = [(i, j, d - i - j) for i in range(d + 1) for j in range(d + 1 - i)]
    D = coefficients(polys, d).tolist()
    L = d + 1
    M = Matrix([row[:L] for row in D])
    assert M.det()
    n = d * (d + 1) // 2
    T = (-M.inv() * Matrix([row[L:] for row in D])).tolist() + [
        [int(i == j) for i in range(n)] for j in range(n)
    ]
    P, Q = [
        Matrix([T[powers.index((i - 1, j + u, k + 1 - u))] for i, j, k in powers[L:]])
        for u in (1, 0)
    ]
    assert P * Q == Q * P
    p = P.charpoly()
    z = lcm(*(int(t.q) for t in p))
    f = fmpz_poly([int(t * z) for t in p])
    assert f.degree() == n and f.discriminant()
    profiles = g.classify(f)
    r = g.sturm(f)
    assert r > 0
    discs.append(int(f.discriminant()))
    return dict(real=r, profiles=profiles, digest=m.digest(list(map(str, f))))


def five(A, B, Y, discs):
    W = g.pencil(A, B)[1]
    _, _, V = m.flats(W)
    M = Matrix(
        [[p(*q) for p in e for q in ((1, 0, 0), (0, 1, 0), (0, 0, 1))] for e in Y]
    )
    L, r = M.transpose().rref()
    assert r == 8
    D = Matrix(L.tolist()[:r]).transpose().tolist()
    reps = {}
    low = Counter()
    for t in combinations(range(16), 5):
        v = rows([V[j] for j in t])
        if len(v) < 4:
            low[len(v)] += 1
            continue
        if len(v) == 5:
            v = rows([D[j] for j in t])
            assert len(v) == 5
        reps.setdefault(v, []).append(t)
    out = []
    for v, T in reps.items():
        S = []
        source, mat = (V, W) if len(v) == 4 else (D, Y)
        for i in T[0]:
            if Matrix([source[j] for j in S + [i]]).rank() > len(S):
                S.append(i)
        assert len(S) == len(v)
        out.append(
            dict(labels=T[0], rows=S, count=len(T), **field([mat[j] for j in S], discs))
        )
    assert Counter(len(v) for v in reps) == {4: 25, 5: 156}
    t = (0, 1, 3, 7, 12)
    _, U = basis(A)
    assert types(rows([U[j] for j in t]), []) == "all"
    v = rows([D[j] for j in t])
    assert len(rows([V[j] for j in t])) == 5
    return dict(low=sorted(low.items()), classes=out, odd=t, representative=reps[v][0])


def components(i, t):
    f = list(range(12))
    for j, (a, b) in enumerate(m.base.DATA[i]["edges"]):
        if j not in t:
            f = [f[a] if x == f[b] else x for x in f]
    return len(set(f)) if len(set(f[8:])) == 4 else 0


def padded(A, B, discs):
    W = g.pencil(A, B)[1]
    _, _, V = m.flats(W)
    assert g.full(W[:5]) == 10 or g.full(W) == 10
    reps = {}
    counts = Counter()
    for n in range(17):
        for t in combinations(range(16), n):
            if not components(181, t) or not (c := components(182, t)):
                continue
            v = rows([V[j] for j in t])
            assert len(v) == n + 1 - c >= 3
            counts[n, len(v)] += 1
            if len(v) == 5:
                continue
            if v not in reps:
                S = []
                for i in t:
                    if Matrix([V[j] for j in S + [i]]).rank() > len(S):
                        S.append(i)
                assert len(S) == len(v)
                X = [W[j] for j in S]
                if len(v) == 3:
                    P = m.cofactor(X)
                    q = next(
                        q
                        for q in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0))
                        if not P(*q)
                    )
                    r = dict(labels=t, rows=S, zero=q)
                else:
                    assert len(v) == 4
                    f, h = g.isolate(X)
                    real = g.sturm(f)
                    assert real > 0
                    profiles = g.classify(f)
                    discs.append(int(f.discriminant()))
                    r = dict(
                        labels=t,
                        rows=S,
                        profiles=profiles,
                        real=real,
                        digest=m.digest([list(map(str, p)) for p in (f, h)]),
                    )
                reps[v] = (r, Counter())
            reps[v][1][n] += 1
    support = [dict(**r, sizes=sorted(c.items())) for r, c in reps.values()]
    assert len(support) == 10
    return dict(
        classes=support,
        counts=[[n, counts[n, 3], counts[n, 4], counts[n, 5]] for n in range(6, 17)],
    )


def run():
    A, B = g.load(181), g.load(182)
    discs = []
    fields = chart(182, discs)[-1]
    six, Y = joint(A, B)
    support = five(A, B, Y, discs)
    pads = padded(A, B, [])
    return dict(
        fields=fields,
        six=six,
        five=support,
        padded=pads,
        independence=g.products(discs),
        means=table(182),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
