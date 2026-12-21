"""Varying cycle frame check for the interval Stokes form, including dH terms."""

import operator
import sys
from collections import Counter, defaultdict
from functools import cache, reduce
from importlib import import_module
from itertools import combinations, pairwise
from math import comb, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
iv = import_module("interval_four")
sc = import_module("soft_core")
brute = sc.brute
Q = iv.Q
Mat = iv.Mat


def wedge(x, y):
    r = defaultdict(Q)
    for a, v in x.items():
        for b, w in y.items():
            if a & b:
                continue
            m = a
            par = 0
            while m:
                u = m & -m
                m ^= u
                par += (b & (u - 1)).bit_count()
            r[a | b] += (-1) ** par * v * w
    return {u: v for u, v in r.items() if v}


def pullback(t, C, beta, Y):
    # Domain columns dt_1 through dt_(E-1), then gap columns. Use times t perfect squares.
    E = C.ncols()
    h = C.nrows()
    j = beta.ncols()
    root = [isqrt(x) for x in t]
    assert [x * x for x in root] == t
    A = C * iv.diag(root)
    # At this point choose an orientation-reversing H. Specify its first
    # derivative independently along every chart coordinate. The terms in
    # dH cancel on the affine plane A xi = beta delta.
    H = Mat(
        [
            [2 + k - col if k > col else int(k == col) for col in range(h)]
            for k in range(h)
        ]
    )
    for k in range(h):
        H[0, k] = -H[0, k]
    assert H.det() == -1
    J = H * A
    delta = Mat([[v * v + 1] for v in range(1, j + 1)]) if j else Mat(0, 1)
    v = beta * delta
    M = (J * J.transpose()).inv()
    cond = (
        Mat([[int(r == s) for s in range(E)] for r in range(E)]) - J.transpose() * M * J
    )
    x = J.transpose() * M * (H * v)
    means = []
    terms = []
    for p in range(E - 1 + j):
        dA = Mat(h, E)
        dv = Mat(h, 1)
        if p < E - 1:
            for r in range(h):
                dA[r, p + 1] = C[r, p + 1] / (2 * root[p + 1])
        else:
            for r in range(h):
                dv[r, 0] = beta[r, p - E + 1]
        dH = Mat(
            [[(1 + r) * (s - p) + 2 * (r == s) for s in range(h)] for r in range(h)]
        )
        dJ = H * dA + dH * A
        means.append(H * dv + dH * v - dJ * x)
        terms.append(dJ)
    # Antisymmetrized conditional covariance in exterior algebra.
    V = [m * cond * 2 for m in terms]
    pair = defaultdict(dict)
    for p, q in combinations(range(len(means)), 2):
        z = V[p] * terms[q].transpose()
        z = z - z.transpose()
        for i, k in combinations(range(h), 2):
            if z[i, k]:
                pair[i, k][(1 << p) | (1 << q)] = z[i, k]
    mu = [{1 << p: g[i, 0] for p, g in enumerate(means) if g[i, 0]} for i in range(h)]

    @cache
    def Wick(rows):
        if not rows:
            return {0: Q(1)}
        a, *later = rows
        v = Counter(wedge(mu[a], Wick(tuple(later))))
        for k, r in enumerate(later):
            w = wedge(pair[a, r], Wick(tuple(later[:k] + later[k + 1 :])))
            v.update({i: (-1) ** k * u for i, u in w.items()})
        return {i: u for i, u in v.items() if u}

    # The holomorphic blocks transform tensorially. Fill the remaining
    # columns by minors after the exterior Wick products are formed.
    G = H * C
    k = Mat([[G[i, r] * Y[r, mu] for r in range(E)] for mu in [0, 1] for i in range(h)])
    val = Q()
    bits = (1 << (E - 1 + j)) - 1
    for sel, coef in Wick(tuple(range(h))).items():
        rest = bits ^ sel
        if rest >> (E - 1):
            continue
        sg = next(iter(wedge({sel: 1}, {rest: 1}).values()))
        cols = [r + 1 for r in range(E - 1) if rest >> r & 1]
        val += sg * coef * iv.take(k, range(2 * h), cols).det()
    return val * H.det()


def ladder(h, L):
    """Two rails joined by h-L+2 rungs and a path carrying L-2 extra probes."""
    width = h - L + 2
    edges = [(2 * i, 2 * i + 1) for i in range(width)] + [
        (i, i + 2) for i in range(2 * width - 2)
    ]
    nodes = 2 * width
    for j in range(L - 2):
        edges.append((0 if j == 0 else nodes + j - 1, nodes + j))
    labels = {nodes + L - 3 if L > 2 else 0: 0, 1: 1}
    for j in range(nodes + L - 2):
        labels.setdefault(j, len(labels))
    es = tuple((labels[x], labels[y]) for x, y in edges)
    deg = Counter(x for e in es for x in e)
    pend = tuple(x for x in range(len(deg)) if deg[x] + int(x < 2) < 3)
    assert len(pend) == L
    return es, pend


def folded(h, L):
    edges, probes = ladder(h, L)
    E = len(edges) + L
    t = [(2 * v + 3) ** 2 for v in range(E)]
    sigma, F, C0, K, V, _g, cov, _S, _U, Y = iv.geom(edges, probes, t)
    assert F
    J = list(iv.stencil(C0, K))
    assert J
    j = L - 1
    D, C, flags, _ = iv.frame(edges, probes)
    order = list(range(1, L)) + [0]
    heads = [2 * (E - L + k) + 1 for k in order]
    P = iv.sign(heads + reduce(operator.iadd, flags, []))
    # positive cycle orientation test via det(D^T,C)
    chi = (Mat(D.transpose().tolist() + C.tolist()).det() > 0) * 2 - 1
    beta = Mat(h, j)
    for a in range(j):
        for i in range(h):
            beta[i, a] = -sum(C[i, E - L + k] for k in order[: a + 1])
    v = pullback(t, C, beta, Y) * P * chi * (-1) ** (comb(h, 2) + h * j)
    tau = [sum(a * a + 1 for a in range(1 + order.index(k), j + 1)) for k in range(L)]
    means = V * Mat([[x - tau[-1]] for x in tau[:-1]]) / 2

    @cache
    def moment(cols):
        if not cols:
            return Q(1)
        r = cols[0]
        return means[r, 0] * moment(cols[1:]) + sum(
            cov[r, s] * moment(cols[1:k] + cols[k + 1 :])
            for k, s in enumerate(cols)
            if k
        )

    w = sigma * sum(moment(cols) * r for cols, r in J)
    assert v == w, (h, L, v, w)
    assert v
    return len(J)


def bulk(g):
    E = g.ne
    t = [(v + 2) ** 2 for v in range(E)]
    s = [(0, 0)] * (g.nv - 4) + [(1, 2), (-2, 1), (4, 7), (-3, -10)]
    C = Mat(g.cycle_matrix())
    Y = Mat(
        [
            [Q(x.numerator, x.denominator) for x in row]
            for row in brute.currents(g, t, s)
        ]
    )
    d = brute.density(g, t, s, T=1, check_basic=True)
    U = (C * iv.diag(t) * C.transpose()).det()
    v = pullback(t, C, Mat(C.nrows(), 0), Y)
    assert v == t[0] * U**2 * Q(d.coeff.numerator, d.coeff.denominator)
    assert v


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for h in range(1, 7):
        for L in range(2, h + 2):
            print("folded h L minors", h, L, folded(h, L), flush=True)
    for i in [11, 14, 32, 39, 44]:
        edges = [edge for chain in sc.graphs[i]["chains"] for edge in pairwise(chain)]
        bulk(sc.Graph(10, edges))
        print("bulk four-cycle Pfaffian", i, flush=True)
