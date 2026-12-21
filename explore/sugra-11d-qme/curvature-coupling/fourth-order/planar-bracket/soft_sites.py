"""Four-loop replay of the summed insertion and its first cubic marking.

All reported integers use the soft_core.py numerator normalization. A marked
numerator carries two additional powers of U. The optional first argument
is the repository root.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import chain, combinations, pairwise, permutations
from math import factorial, prod
from pathlib import Path
from unittest.mock import patch

import networkx as nx
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str((Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[5]) / "code"))

from htk import brute
from htk.graph import Graph
from htk.linalg import inverse

import soft_core
from soft_core import area, exact, graphs, sign


def flags(E):
    rows = [[] for i in range(9)]
    for h, (v, w) in enumerate(E):
        rows[v].append(2 * h)
        rows[w].append(2 * h + 1)
    for i in (6, 7, 8):
        rows[i].append(24 + i - 6)
    return rows, sign(list(chain.from_iterable(rows)))


def census():
    old = []
    for i, row in enumerate(graphs):
        for j in range(6, 10):
            edges = []
            for segment in row["chains"]:
                edges.extend(pairwise([x - int(x > j) for x in segment if x != j]))
            g = nx.MultiGraph(edges)
            for h, (other, rep, ind) in enumerate(old):
                if nx.is_isomorphic(g, other):
                    ind.append((i, j))
                    break
            else:
                old.append((g, edges, [(i, j)]))
    return old


def split(E, j):
    H = list(E)
    v, w = E[j]
    H[j] = (v, 9)
    H.append((9, w))
    return H


def checksign(E, j):
    H = split(E, j)
    G = Graph(9, E)
    G2 = Graph(10, H)
    T = G.spanning_tree()
    C = G.cycle_matrix()
    D = G2.cycle_matrix(T + [12])
    ratio = G2.sigma(T + [12]) * G.sigma(T)
    D[0] = [-x for x in D[0]]
    assert ratio == -1 and all(a[:12] == b and a[12] == b[j] for a, b in zip(D, C)), (
        ratio,
        j,
    )
    rows, P = flags(E)
    h = [
        [w + 2 if w >= 24 else 25 if w == 2 * j + 1 else w for w in row] for row in rows
    ] + [[2 * j + 1, 24, 29]]
    assert sign(list(chain.from_iterable(h))) == P


def aut(g):
    return sum(
        1 for f in nx.algorithms.isomorphism.MultiGraphMatcher(g, g).isomorphisms_iter()
    ) * prod(
        factorial(n) for n in Counter(tuple(sorted(e)) for e in g.edges()).values()
    )


def zi(x):
    return exact(x.numerator, x.denominator)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mat(v):
    return fmpz_mat(v)


def reduce(E, T, Q):
    G = Graph(9, E)
    rows, P = flags(E)
    C = G.cycle_matrix()
    M = [[sum(t * x * y for t, x, y in zip(T, c, h)) for h in C] for c in C]
    U = int(mat(M).det())
    adj = [[zi(v * U) for v in row] for row in inverse(M)]
    W = list(zip(*C))
    pair = [[dot(v, [dot(r, u) for r in adj]) for u in W] for v in W]
    lam = [(0, 0)] * 6 + [(1, 0), (0, 1), (-1, -1)]
    y = [[zi(U * x) for x in z] for z in brute.currents(G, T, lam)]
    X = [area(Q, z) for z in y]
    assert all(not sum(t * c * x for t, c, x in zip(T, row, X)) for row in C)
    # det[[L],[Qperp]]=1, L(Q)=1
    Y = [z[0] * Q[0] if abs(Q[0]) == 1 else z[1] * Q[1] for z in y]
    phi = [zi(U * area(z, Q)) for z in brute.potentials(G, T, lam)]
    assert all(phi[v] - phi[u] == x * t for (u, v), x, t in zip(E, X, T))
    K = [
        [
            sum((phi[u] + phi[v]) * t * x * y for (u, v), t, x, y in zip(E, T, c, h))
            for h in C
        ]
        for c in C
    ]
    R = (mat(K) * mat(adj)).tolist()  # 2 U^2 times K G^{-1} in the note

    def factor(flag):
        sg = (-1) ** (1 + flag % 2)
        e = flag // 2
        return sg * Y[e], sg * X[e], [sg * v for v in W[e]]

    Z = []
    DZ = []
    for v, (i, j, k) in enumerate(rows):
        A, B, c = factor(i)
        D, H, f = factor(j)
        Z.append(exact(A * H - B * D, U))
        L = [p * H - q * B for p, q in zip(c, f)]
        DZ.append([2 * U * phi[v] * z - dot(row, L) for row, z in zip(R, L)])
    allz = prod(Z)
    dz = [
        sum(row[h] * prod(Z[:j] + Z[j + 1 :]) for j, row in enumerate(DZ))
        for h in range(4)
    ]

    def shift(c):
        return [-dot(row, c) for row in R]

    def column(c, a, b):
        return [x * a for x in c] + [x * b for x in c]

    mark = sum(z * z for z in Z)
    extras = [
        2 * allz * sum(row[h] * Z[j] for j, row in enumerate(DZ)) for h in range(4)
    ]
    A = B = extra = 0
    for J in combinations(range(1, 12), 4):
        u = int(mat([W[j] for j in J]).det())
        if not u:
            continue
        a, b, c, h = J
        q = pair[a][b] * pair[c][h] + pair[a][c] * pair[b][h] + pair[a][h] * pair[b][c]
        if not q:
            continue
        H = tuple(r for r in range(1, 12) if r not in J)
        pre = sign(J + H) * u * q
        cols = [column(W[j], Y[j], X[j]) for j in H]
        A += pre * int(mat(cols + [dz + [0] * 4]).det())
        extra += pre * int(mat(cols + [extras + [0] * 4]).det())
        for m, j in enumerate(H):
            col = cols[:]
            col[m] = column(W[j], 1, 0)
            B += pre * int(mat(col + [shift(W[j]) + [0] * 4]).det()) * allz * U
    return P * (A + B), P * ((A + B) * mark + extra), T[0] * U**7, P * B


def reduced(E, T):
    vals = [reduce(E, T, q) for q in [(-2, -1), (1, -1), (1, 2)]]
    return tuple(exact(sum(v[k] for v in vals), vals[0][2]) for k in [0, 1]) + (
        F(sum(v[3] for v in vals), vals[0][2]),
    )


def at_split(E, T, j, quarter):
    H = split(E, j)
    t = list(T) + [T[j] * quarter // 4]
    t[j] -= t[-1]
    with patch.object(soft_core, "graphs", [{"chains": H}]):
        s = soft_core.Soft(0, t)
    linear = marked = 0
    # The last slot is the physical soft insertion. The other three permute.
    for perm in permutations((1, 2, 3)):
        values = []
        for tau in (0, 1, -1, 2, -2):
            p = [(-2 * tau, -tau), (1, 0), (0, 1), (2 * tau - 1, tau - 1)]
            values.append(s.factors(s.flow([p[i] for i in (*perm, 0)])))
        (b0, z0), (b1, z1), (bm, _zm), (b2, _z2), (bn, _zn) = values
        assert not b0 and not z0[-1]
        b = [
            0,
            exact(8 * (b1 - bm) - b2 + bn, 12),
            exact(16 * (b1 + bm) - b2 - bn, 24),
            0,
        ]
        for x, y in zip(z0, z1):
            b = soft_core.multiply(b, [x, y - x], 3)
        assert not any(b[:2])
        weight = sign((*perm, 0)) * s.shuffle * T[j]
        linear += weight * b[3]
        marked += weight * (
            b[3] * sum(x * x for x in z0)
            + 2 * b[2] * sum(x * (y - x) for x, y in zip(z0, z1))
        )
    return linear, marked


def verify():
    originals = [
        nx.MultiGraph([e for c in row["chains"] for e in pairwise(c)]) for row in graphs
    ]
    assert all(aut(g) == row["aut"] for g, row in zip(originals, graphs))
    T = list(range(4, 49, 4))
    histogram = Counter()
    skew = []
    for k, (g, E, ids) in enumerate(census()):
        valid = []
        total = [0, 0]
        for j in range(12):
            checksign(E, j)
            H = nx.MultiGraph(split(E, j))
            index = next(
                (i for i, v in enumerate(originals) if nx.is_isomorphic(v, H)), None
            )
            left, mid, right = [at_split(E, T, j, quarter) for quarter in (1, 2, 3)]
            assert all(a + c == 2 * b for a, b, c in zip(left, mid, right))
            if index is None:
                assert not any((*left, *mid, *right))
            else:
                valid.append(index)
            total = [x + y for x, y in zip(total, mid)]
        n = aut(g)
        counts = {i: F(j, n) for i, j in Counter(valid).items()}
        target = {
            i: F(j, graphs[i]["aut"]) for i, j in Counter(i for i, v in ids).items()
        }
        assert counts == target
        histogram[len(valid)] += 1
        x, y, b = reduced(E, T)
        if b:
            skew.append(k)
        if k == 3:
            print("vertex to column ratio on (3,8)", (x - b) / b)
            assert (x - b) / b == F(
                23869185822036517780259575107655167, 457622450929749562535092035656960
            )
        assert [x, y] == total
        print(k, ids[0], n, len(valid), x, y, flush=True)
    assert histogram == {3: 18, 6: 4, 9: 3, 12: 9}
    print("sites per graph and graph counts", sorted(histogram.items()))
    print("nonzero column terms", len(skew), skew)
    print(
        "direct checks",
        34 * 12,
        "sites",
        34 * 12 * 3 * 6,
        "assignments at three fractions",
    )


if __name__ == "__main__":
    verify()
