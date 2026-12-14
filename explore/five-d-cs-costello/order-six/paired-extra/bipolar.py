"""Acyclic-flow volumes, signed reciprocity exclusions and sharp box bounds."""

import json
import math
import sys
from itertools import product
from functools import lru_cache
from hashlib import sha256
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter

from sympy import Matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cartan"))
import shift as sh
from shift import contacts as sc

sys.path.insert(0, str(sh.HERE.parent / "paired-extra"))
import optimum


def terms():
    known = sh.polynomial_tables()
    primal = sc.vectors
    sc.vectors = optimum.vectors
    try:
        raw, out, _ = sc.collapse({})
    finally:
        sc.vectors = primal
    pending = []
    for x in (sc.HERE / "pending.jsonl").read_text().splitlines():
        i, w, t = json.loads(x)
        assert i not in known and w == list(sc.source(sc.key(w)))
        row = Counter(out[i, sc.key(w)])
        assert {j: str(q) for j, q in row.items() if j % 2 == 0} == dict(t)
        pending.append([i, w, [row[j] for j in (0, 3, 5, 6, 2, 4)]])
    assert len(pending) == sum(i not in known for i, k in out) == 9716

    def finite(weight):
        z = [[Q(0) for j in range(5)] for d in range(7)]
        for (i, k), r in weight.items():
            if i not in known:
                continue
            order, poly = known[i]
            a, b, c, d = [sc.P[sc.source(k)[s]] for s in order]
            x, y, t = map(
                lambda p: p[0][0] * p[1][1] - p[0][1] * p[1][0],
                ((a, b), (d, c), (a, c)),
            )
            for u, v, values in poly:
                g = x ** (6 - u - v) * y**u * t**v
                if g:
                    for l, w in r.items():
                        for j, q in enumerate(values):
                            z[l][j] += g * w * q
        return z

    Z = finite(raw)
    assert Z == finite(out)
    bare = json.loads((sh.HERE / "resolve.json").read_text())["bare_six_loop"]
    F = [
        [z - Q(q) for z, q in zip(Z[d], bare[d][0] + [0] * 3)]
        for d in (0, 3, 5, 6, 2, 4)
    ]
    return pending, F


bases = json.loads((HERE.parent / "census/receipt_10.json").read_text())["census"][
    "core_rows"
]


def split(g, i, j):
    edges = []
    for k, (a, b) in enumerate(bases[g]["edges"]):
        path = [a] + [x for x, n in ((10, i), (11, j)) if k == n] + [b]
        edges += list(zip(path, path[1:]))
    return edges


def orient(g, i, j):
    # Both directions must occur on each internal star. Fix source and sink first.
    edges = split(g, i, j)
    inc = [[] for _ in range(12)]
    for k, (a, b) in enumerate(edges):
        inc[a].append((k, 1))
        inc[b].append((k, -1))
    arr = [0] * 17
    for k, s in inc[10]:
        arr[k] = s
    for k, s in inc[11]:
        assert not arr[k] or arr[k] == -s
        arr[k] = -s

    def step(left):
        if not left:
            src = [x if q == 1 else y for (x, y), q in zip(edges, arr)]
            dst = [x if q == -1 else y for (x, y), q in zip(edges, arr)]
            deg = [0] * 12
            adj = [[] for _ in deg]
            incoming = [[] for _ in deg]
            for k, (u, v) in enumerate(zip(src, dst)):
                deg[v] += 1
                adj[u].append(k)
                incoming[v].append(k)
            order = [10]
            for u in order:
                for k in adj[u]:
                    v = dst[k]
                    deg[v] -= 1
                    if not deg[v]:
                        order.append(v)
            if len(order) == 12:
                reach = [1 << k for k in range(12)]
                for v in reversed(order):
                    for k in adj[v]:
                        reach[v] |= reach[dst[k]]
                yield [(incoming[v], adj[v]) for v in order[:-1]], tuple(src), tuple(
                    dst
                ), tuple(reach)
            return
        idx = max(left, key=lambda i: sum(int(arr[k] != 0) for k, s in inc[i]))
        vals = inc[idx]
        unset = [k for k, s in vals if not arr[k]]
        for choice in product([-1, 1], repeat=len(unset)):
            for k, q in zip(unset, choice):
                arr[k] = q
            if abs(sum(arr[k] * s for k, s in vals)) == 1:
                yield from step(left - {idx})
        for k in unset:
            arr[k] = 0

    yield from step(set(range(10)))


def volume(steps):
    # basis incoming monomials x^a/a!
    terms = {(0,) * 17: 1}
    for inp, out in reversed(steps):
        acc = Counter()
        if len(out) == 2:
            j, k = out
            for p, t in terms.items():
                r = list(p)
                r[k] = r[j] = 0
                e = p[j] + p[k] + 1
                if inp:
                    r[inp[0]] = e
                else:
                    assert e == 6

                acc[tuple(r)] += t
        else:
            (j,) = out
            l, m = inp
            for p, t in terms.items():
                r = list(p)
                r[j] = 0
                for a in range(p[j] + 1):
                    r[l] = a
                    r[m] = p[j] - a
                    acc[tuple(r)] += t
        terms = acc
    assert len(terms) == 1
    return terms[(0,) * 17]


@lru_cache(None)
def table(g, i, j):
    return [(volume(m), x, y, r) for m, x, y, r in orient(g, i, j)]


def variant(g, a, b):
    i, j = a
    k, l = b
    s, t = i[0], j[0]

    def edge(p):
        return p[0] + int(p > i) + int(p > j)

    v, u = edge(k), edge(l)
    totals = [0] * 3
    for count, x, y, r in table(g, s, t):
        if v == u:
            sign = 1 if x[v] == split(g, s, t)[v][0] else -1
        elif r[y[v]] >> x[u] & 1:
            sign = 1
        elif r[y[u]] >> x[v] & 1:
            sign = -1
        else:
            sign = 0
        totals[sign] += count
    return totals


def dual(g, w):
    assert [[p[0], p[-1]] for p in g["chains"]] == bases[g["core"]]["edges"]
    pos = [(i, j) for i, p in enumerate(g["chains"]) for j in range(len(p) - 2)]
    assert [r for p in g["chains"] for r in p[1:-1]] == list(range(10, 14))
    a, b = [tuple(p for p, k in zip(pos, w) if k // 2 == c) for c in (0, 1)]
    R, S = variant(g["core"], a, b), variant(g["core"], b, a)
    return R, S


def prim(row):
    t = math.lcm(*(q.denominator for q in row))
    w = [int(q * t) for q in row]
    g = math.gcd(*w)
    if next(x for x in w if x) < 0:
        g = -g
    return tuple(i // g for i in w), Q(abs(g), t)


def constants(n):
    pi = 4 * sum(
        Q((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for k in (2, 3) for j in range(n)
    )
    log = 2 * sum(Q(1, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))
    beta = lambda a: sum(Q((-1) ** j, (2 * j + 1) ** a) for j in range(n))
    z = sum(Q(1, j**3) for j in range(1, n + 1))
    return pi, log, z, beta(2), beta(4)


def enclosure():
    a, b, c, d, e = constants(80)
    A, _, _, D, E = constants(81)
    B = b + Q(9, 4 * 161 * 3**161)
    C = c + Q(1, 2 * 80**2)
    return [
        (Q(1), Q(1)),
        (a * a, A * A),
        (a**4, A**4),
        (c - 2 * A * A * B / 21, C - 2 * a * a * b / 21),
        (4 * e + a * a * d / 6, 4 * E + A * A * D / 6),
    ]


def bound(row, intervals):
    return tuple(
        sum(x * I[j ^ (x < 0)] for x, I in zip(row, intervals)) for j in (0, 1)
    )


def optimize(h, T, F):
    shift = (
        [Q(-68, 81), Q(1, 9), Q(-8, 9), Q(-1324, 27)]
        if h == 4
        else [Q(-2, 81), Q(1, 54), Q(1, 54), Q(-371, 27)]
    )
    active = Counter()
    pos = [Q(0)] * 4
    radius = Q(0)
    for row, v in T.items():
        r = row[h] + sum(a * b for a, b in zip(row, shift))
        radius += v * abs(r)
        if r:
            for j in range(4):
                pos[j] += v * row[j] * (1 if r > 0 else -1)
        elif any(row[:4]):
            t, k = prim(list(map(Q, row[:4])))
            active[t] += v * k
    rays = sorted(active)
    mat = Matrix(rays).T
    piv = list(mat.rref()[1])
    inv = mat[:, piv].inv()
    free = (
        [Q(-7, 914), 0]
        if h == 4
        else list(
            map(
                Q,
                ("-843/674", "-190/957", "-4627/710", "-70/257", "-50/603", "-45/277"),
            )
        )
    )
    non = [j for j in range(len(rays)) if j not in piv]
    assert len(non) == len(free)
    sol = [Q(f) for f in inv * (-Matrix(pos) - mat[:, non] * Matrix(free))]

    Fint = [bound(row, enclosure()) for row in F]
    slack = [active[rays[j]] - abs(z) for j, z in zip(non, free)]
    for i, (j, z) in enumerate(zip(piv, sol)):
        lo, hi = bound(list(map(Q, inv[i, :])), Fint[:4])
        slack.append(active[rays[j]] - abs(z) - max(abs(lo), abs(hi)))
    assert min(slack) > Q(1, 1000)
    center = [
        f + sum(x * v for x, v in zip(shift, col)) for f, col in zip(F[h], zip(*F[:4]))
    ]
    l, r = bound(center, enclosure())
    floor = (l - radius) * 1000 // 1
    ceil = -((-(r + radius)) * 1000 // 1)
    return dict(
        shift=list(map(str, shift)),
        center=list(map(str, center)),
        radius=str(radius),
        active=[[list(y), str(active[y])] for y in rays],
        piv=piv,
        dual_free=list(map(str, free)),
        dual_basic=list(map(str, sol)),
        slack_floor_milli=min(slack) * 1000 // 1,
        limits_milli=[floor, ceil],
    )


def evaluate(V, p, F):
    T = Counter()
    digest = sha256()

    counts = Counter()
    for (i, w, x), (j, u, R, S) in zip(p, V, strict=True):
        assert i == j and w == u
        row, c = prim(x)
        assert 0 < sum(R) <= 720 and 0 < sum(S) <= 720
        subtotal = sum(R) * sum(S)
        exclude = R[1] * S[2] + R[2] * S[1]
        vol = Q(subtotal - exclude, 720**2)
        counts["improved"] += int(exclude > 0)
        counts["product"] += subtotal
        counts["excluded"] += exclude
        if vol:
            T[row] += c * vol
        digest.update((json.dumps([i, w, R, S], separators=(",", ":")) + "\n").encode())
    l, h = Q(-1, 696), Q(1, 829)
    T[0, 0, 0, 1, 0, 0] += (h - l) / 2
    F[3][0] -= (h + l) / 2
    return dict(
        rows=len(p),
        digest=digest.hexdigest(),
        counts=counts,
        constant_rows=[list(map(str, row)) for row in F],
        answers={str(2 * h - 6): optimize(h, T, F) for h in (4, 5)},
    )


if __name__ == "__main__":
    p, F = terms()
    V = ([i, w, *dual(sc.GRAPHS[i], w)] for i, w, q in p)
    print(json.dumps(evaluate(V, p, F), indent=2))
