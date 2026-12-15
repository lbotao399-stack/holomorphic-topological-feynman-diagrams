"""Check of Lemma lem:cotree (RING.md, s08): T = 0 kernel numerators are sums of convergent monomials.

Omega_Gamma prod y^m = Q(t, lambda) U^{-q'} iota_E d^N t,  q' = H(n+1) + |m|,
Y^i_e = U y^i_e = sum_T prod_{f not in T} t_f j^{T,i}_e  (tree flows, B^T j^T = lambda^i),
f_k = coefficient of wedge_{e != k} dt_e in wedge_{i,r} (sum_e C_re Y^i_e dt_e) prod (Y^i_e)^{m_ei},
checks: (0) U y = Y at a rational point; (1) t_k | f_k, f_0/t_0 = +-f_1/t_1 =: Q;
(2) every monomial t^{alpha - 1} of Q: alpha >= 1, sum alpha = n q', sum_{e in S} alpha_e > q' h(S)
for every nonempty proper edge set S.
python3 check_monomials.py  -> stdout log
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import reduction as R  # noqa: E402

CASES = [("D2n2-1", 2, []), ("D2n2-1", 2, [(0, 0, 1), (2, 1, 2)]), ("D2n3-1", 2, []), ("D2n3-2", 2, []),
         ("D2n3-3", 2, []), ("D2n3-3", 2, [(1, 0, 1)]), ("D3n2-1", 3, []), ("D3n2-2", 3, [(0, 2, 1)]),
         ("D2n4-7", 2, [])]


def comp(nv, adj_edges, start, removed):
    seen = {start}
    stack = [start]
    while stack:
        x = stack.pop()
        for k, (a, b) in adj_edges:
            if k == removed:
                continue
            for u, w in ((a, b), (b, a)):
                if u == x and w not in seen:
                    seen.add(w)
                    stack.append(w)
    return seen


def tree_flow(nv, edges, T, lam):
    tedges = [(k, edges[k]) for k in T]
    j = [Fraction(0)] * len(edges)
    for k in T:
        A = comp(nv, tedges, edges[k][0], k)
        j[k] = sum((lam[v] for v in A), Fraction(0))
    return j


def cycle_matrix(nv, edges, T0):
    tedges = [(k, edges[k]) for k in T0]
    rows = []
    for c in range(len(edges)):
        if c in T0:
            continue
        a, b = edges[c]
        # unit flow from a to b through c ... closed by the tree path b -> a: j with B^T j = 0
        lam = [Fraction(0)] * nv
        lam[b] += 1
        lam[a] -= 1
        j = tree_flow(nv, edges, T0, lam)  # tree flow with outflow lam: carries 1 from b to a
        row = [int(x) for x in j]
        row[c] = 1
        rows.append(row)
    return rows


def check_case(gid, H, word, rng):
    g = GRAPHS[gid]
    nv, edges, n = g["nv"], [tuple(e) for e in g["edges"]], g["n"]
    N = len(edges)
    assert N == H * n + 1
    ctx = R.ctx_for(N)
    gens = ctx.gens()
    trees = list(R.spanning_trees(nv, edges))
    U = R.kirchhoff(nv, edges, ctx)
    lams = []
    for _ in range(H):
        lam = [Fraction(rng.randint(-5, 5)) for _ in range(nv - 1)]
        lam.append(-sum(lam))
        lams.append(lam)
    Y = []
    for i in range(H):
        Yi = [ctx.from_dict({}) for _ in range(N)]
        for T in trees:
            j = tree_flow(nv, edges, T, lams[i])
            Ts = set(T)
            mono = ctx.from_dict({tuple(0 if e in Ts else 1 for e in range(N)): 1})
            for e in range(N):
                if j[e] != 0:
                    assert j[e].denominator == 1
                    Yi[e] = Yi[e] + int(j[e]) * mono
        Y.append(Yi)
    # (0) U y = Y at a rational point (y = t^{-1} B Lambda^{-1} lambda, grounded at nv-1)
    tval = [Fraction(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(N)]
    Bm = [[(1 if v == a else 0) - (1 if v == b else 0) for v in range(nv - 1)] for a, b in edges]
    Lam = [[sum(Bm[e][u] * Bm[e][v] / tval[e] for e in range(N)) for v in range(nv - 1)] for u in range(nv - 1)]
    ok0 = True
    for i in range(H):
        phi = solve(Lam, lams[i][:nv - 1])
        y = [sum(Bm[e][v] * phi[v] for v in range(nv - 1)) / tval[e] for e in range(N)]
        Uv = evalp(U, tval)
        ok0 &= all(Uv * y[e] == evalp(Y[i][e], tval) for e in range(N))
    C = cycle_matrix(nv, edges, trees[0])
    assert all(sum(C[r][e] * Bm[e][v] for e in range(N)) == 0 for r in range(n) for v in range(nv - 1))
    wordpoly = ctx.from_dict({tuple([0] * N): 1})
    for e, i, p in word:
        for _ in range(p):
            wordpoly = wordpoly * Y[i][e]
    qp = H * (n + 1) + sum(p for _, _, p in word)

    def fk(k):
        cols = [e for e in range(N) if e != k]
        total = ctx.from_dict({})
        for parts in ordered_partitions(cols, H, n):
            perm = [c for S in parts for c in S]
            sgn = perm_sign([cols.index(c) for c in perm])
            term = ctx.from_dict({tuple([0] * N): sgn})
            zero = False
            for i, S in enumerate(parts):
                d = int(round(np.linalg.det(np.array([[C[r][e] for e in S] for r in range(n)], dtype=float))))
                if d == 0:
                    zero = True
                    break
                term = term * d
                for e in S:
                    term = term * Y[i][e]
            if not zero:
                total = total + term
        return total * wordpoly

    f0, f1 = fk(0), fk(1)
    Q0 = f0 / gens[0]
    Q1 = f1 / gens[1]
    ok1 = (Q0 == Q1) or (Q0 == -Q1)
    if Q0.is_zero():
        return dict(id=gid, H=H, word=word, q=qp, monomials=0, ok0=ok0, ok1=ok1, ok2=True, zero=True)
    ex = np.array([[int(x) for x in e] for e in Q0.to_dict()], dtype=np.int64)
    alpha = ex + 1
    ok2 = bool((alpha.sum(axis=1) == n * qp).all())
    for mask in range(1, (1 << N) - 1):
        S = [e for e in range(N) if mask >> e & 1]
        h = cyclomatic(nv, [edges[e] for e in S])
        ok2 &= bool((alpha[:, S].sum(axis=1) > qp * h).all())
    return dict(id=gid, H=H, word=word, q=qp, monomials=len(alpha), ok0=ok0, ok1=ok1, ok2=ok2, zero=False)


def cyclomatic(nv, es):
    parent = list(range(nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    r = 0
    for a, b in es:
        x, y = find(a), find(b)
        if x != y:
            parent[x] = y
            r += 1
    return len(es) - r


def ordered_partitions(cols, H, n):
    if H == 0:
        yield []
        return
    for S in itertools.combinations(cols, n):
        rest = [c for c in cols if c not in S]
        for tail in ordered_partitions(rest, H - 1, n):
            yield [list(S)] + tail


def perm_sign(p):
    p = list(p)
    s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def solve(A, b):
    n = len(A)
    M = [list(map(Fraction, A[i])) + [Fraction(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def evalp(p, t):
    s = Fraction(0)
    for e, c in p.to_dict().items():
        term = Fraction(int(c))
        for x, k in zip(t, e):
            term *= x ** int(k)
        s += term
    return s


GRAPHS = {g["id"]: g for g in json.loads((REPO / "subject" / "atlas" / "graphs.json").read_text())["graphs"]}


def main():
    rng = random.Random(20261214)
    allok = True
    for gid, H, word in CASES:
        r = check_case(gid, H, word, rng)
        allok &= r["ok0"] and r["ok1"] and r["ok2"]
        print(json.dumps(r), flush=True)
    print("all cases pass:", allok)


if __name__ == "__main__":
    main()
