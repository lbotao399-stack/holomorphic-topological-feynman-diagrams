"""Reflection, inverse Laplacian and binary gcd checks on graph 111."""

from importlib import import_module
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from math import gcd
import json, sys
from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z, fmpz_poly as P
import networkx as nx

u = import_module("2026-12-13-z5-extra")
m = u.m
SLOTS = [39, 40, 41, 42, 43, 44, 46]


def doc(i):
    return json.loads((m.base.BULK / f"current_{i}.json").read_bytes())


def scheme(d):
    w = u.vector
    K = w(d["bare"])
    A = []
    g = u.geom
    for e in d["currents"]:
        r = M([[K[0] * x - k * w(v)[0] for k, x in zip(K[1:], w(v)[1:])] for v in e])
        c = M([[1, -1, -1], [1, 0, 0], [0, 1, -1]]) * r
        a = g.primitive(c.entries())
        if Z(A + [a]).rank() > len(A):
            A.append(a)
    assert len(A) == 5
    p = g.minors(A, 2, 4)
    assert Z(p).rank() == 6
    p = g.minors(A, 3, 4)
    assert Z(p).rank() == 8
    assert all(
        not r[i] for r in p for i, (s, x, y) in enumerate(g.terms(3)) if 3 in (s, y)
    )
    p = g.minors(A, 4, 4)
    terms = g.terms(4)
    pure = [t for t in terms if t[0] == 2]
    assert (
        Z(p + [[int(t == x) for x in terms] for t in pure]).rank() == Z(p).rank() == 5
    )
    assert all(
        not r[i]
        for r in p
        for i, (s, x, y) in enumerate(terms)
        if not (s == 2 or (s == 1 and x > 0))
    )
    tails = [[r[terms.index((1, 3 - k, k))] for k in range(3)] for r in p]
    assert Z(tails).rank() == 2
    steps = []
    for a, b, c in tails:
        steps.extend([[a, b, c, 0], [0, a, b, c]])
    assert Z(steps).rank() == 4
    return dict(ranks=[6, 8, 5], binary=2, shifted=4)


def check(first):
    d = doc(111)
    h, planes = first
    for s, b, r, t in zip(SLOTS, h["slots"], d["integrals"], planes, strict=True):
        assert s == b["slot"] == r["slot"] == t["slot"]
        assert b["digest"] == r["scalar_sha256"] and t["digest"] == r["plane_sha256"]
        assert t["euler"]["channels"] == r["channels"]
    E = m.base.DATA[111]["edges"]
    G = nx.Graph(E)
    maps = list(nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    assert len(maps) == 2
    (r,) = [g for g in maps if g[8] != 8]
    assert [r[v] for v in range(8, 12)] == [11, 10, 9, 8]
    lhs = []
    rhs = []
    K = u.vector(d["bare"])

    def add(co, b):
        lhs.append([co.get(k, 0) for k in range(48)])
        rhs.append(b)

    for t in range(3):
        for v in range(11):
            add(
                {3 * j + t: int(a == v) - int(b == v) for j, (a, b) in enumerate(E)},
                [int(v == 8 + t) * z for z in K],
            )
        for j, (a, b) in enumerate(E):
            k = E.index(sorted((r[a], r[b])))
            sg = 1 if r[a] < r[b] else -1
            row = [0] * 48
            row[3 * j + t] += 1
            row[3 * k] += sg
            if t:
                row[3 * k + 3 - t] -= sg
            add(dict(enumerate(row)), [0] * 5)
    assert M(lhs).rank() == 40
    add({46: 1, 47: -1}, [3 * z / 8 for z in K])
    for s, p in zip(SLOTS, planes):
        add({s: 1}, u.vector(p["euler"]["channels"]))
    X = M([u.vector(v) for e in d["currents"] for v in e])
    assert M(lhs).rank() == 48 and M(lhs) * X == M(rhs)
    assert X.rank() == 5
    B = m.path.bounds()
    signs = []
    for row in X.tolist():
        lo, hi = [
            sum(op(x * z for x in B[k]) for k, z in zip(u.CHANNELS, row))
            for op in (min, max)
        ]
        assert lo * hi > 0 or lo == hi == 0
        signs.append(1 if lo > 0 else -1 if hi < 0 else 0)
    assert signs == d["checks"]["signs"]
    return dict(
        charge=scheme(d),
        chart=h,
        planes=planes,
        signs=[signs.count(i) for i in (1, -1, 0)],
        mirror=[r[j] for j in range(12)],
    )


def cubic(A):
    def det(t):
        return int(Z([[x + t * y for x, y in e] for e in A]).det())

    u, p, m = det(0), det(1), det(-1)
    z = int(Z([[y for x, y in e] for e in A]).det())
    return P([u, (p - m) // 2 - z, (p + m) // 2 - u, z])


def mixture():
    ids = (111, 129, 150)
    rows = [doc(j) for j in ids]
    K = M([u.vector(d["bare"]) for d in rows])
    a, rank = Z([u.geom.primitive(w) for w in K.tolist()]).nullspace()
    assert rank == 2
    T = M([w[:2] for w in a.tolist()])
    assert not (K * T).rank()
    H = {}
    for i, d in zip(ids, rows):
        for j, e in enumerate(d["currents"]):
            r = u.geom.primitive((M([u.vector(v) for v in e]) * T).entries())
            H[i, j] = list(zip(r[::2], r[1::2]))

    @lru_cache(None)
    def minor(S):
        return cubic([H[v] for v in S])

    fields = set()

    def test(groups, S):
        d = P([])
        infinity = True
        for group in groups:
            for T in combinations([(i, j) for i in group for j in S], 3):
                p = minor(T)
                if not p:
                    continue
                d = d.gcd(p)
                if p.degree() == 3:
                    infinity = False
                if not infinity and d.degree() == 0:
                    return 3
        if infinity:
            return 0
        if any(f.degree() == 1 for f, mul in d.factor()[1]):
            return 0
        fields.add(tuple(u.geom.primitive(list(d))))
        if d.degree() == 3:
            return 1
        assert d.degree() == 2
        return 1 if d.discriminant() > 0 else 2

    archive = json.loads((m.base.BULK / "z5_111.json").read_bytes())

    def padding(S):
        for i in ids:
            E = m.base.DATA[i]["edges"]
            G = nx.Graph()
            G.add_nodes_from(range(12))
            G.add_edges_from(e for j, e in enumerate(E) if j not in S)
            if any(len(C & {8, 9, 10, 11}) > 1 for C in nx.connected_components(G)):
                return False
        return True

    masks = {k: tuple(i for i in range(16) if k >> i & 1) for k in range(1, 1 << 16)}
    ready = {k: padding(S) for k, S in masks.items()}
    result = []
    for q in archive["profiles"]:
        flags = {}
        calls = 0
        summary = {f + t: [0] * 17 for f in "QRC" for t in ("", "_pad")}
        for k, S in masks.items():
            if any(flags.get(k ^ (1 << j)) == 3 for j in S):
                v = 3
            else:
                v = test(q["groups"], S)
                calls += 1
            flags[k] = v
            for key in "QRC"[:v]:
                summary[key][len(S)] += 1
                if ready.get(k):
                    summary[key + "_pad"][len(S)] += 1
        for key in summary:
            assert summary[key] == q[key]["counts"], (key, summary[key], q[key])
        result.append(dict(groups=q["groups"], calls=calls, hash=m.digest(summary)))
    from flint import nmod_mat
    from math import isqrt

    assert len(fields) == 35
    ref = [int(P(list(map(int, w))).discriminant()) for w in archive["polynomials"]]
    d = [int(P(list(w)).discriminant()) for w in sorted(fields)]
    assert (
        min(d) > 0
        and sorted(sum(i * e == isqrt(i * e) ** 2 for i in ref) for e in d) == [1] * 35
    )
    tests = []
    for p in u.sp.primerange(500, 3000):
        w = [pow(e, (p - 1) // 2, p) for e in d]
        if 0 not in w:
            tests.append([int(i == p - 1) for i in w])
        if len(tests) >= 35 and nmod_mat(tests, 2).rank() == 35:
            break
    assert nmod_mat(tests, 2).rank() == 35
    return dict(profiles=result, fields=len(fields), symbols=len(tests), last_prime=p)


def run(root):
    f = root / "htf111"
    bank = m.base.calibrate()
    first = m.verify_scalar(f, 111, SLOTS), [m.verify_one(f, j, bank) for j in SLOTS]
    return dict(first=check(first), supports=mixture())


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
