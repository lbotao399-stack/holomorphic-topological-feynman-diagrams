"""Pointwise heat-kernel constant at (H,T)=(2,1) for n = 2, 3, 4, 6 (exact, all facets).

Phi_j: position-space fibre integral of prod_e Theta_e (edge forms with all constants,
Theta_e = (4 pi^{5/2})^{-1} e^{-eta_e^2 - y_e.Delta_e} deta_e dy^1_e dy^2_e), coefficient of
dt_0..^j..dt_{N-1}, every term of wedge_e prod_a (dX^a_e - c_a J^a_e dt_e) expanded with its
explicit permutation sign (logic of deepen/normalization/verify/v2_pointwise.py, loop restricted
to cotree triples since every other assignment has a vanishing incidence minor).
Claim:  Phi_j = c_n * D(t) * (-1)^j t_j  for every facet j,
        c_n = (-1)^{n(n-1)/2} (8 pi^{5/2})^{-n},
D(t) the htk cycle-Pfaffian density (htk.brute.density) and, independently, vcore.density_slice.
"""
import argparse
import itertools
import json
import random
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'code'))
sys.path.insert(0, str(REPO / 'deepen/normalization/verify'))
sys.path.insert(0, str(REPO / 'explore/ht-families/verify'))
import htk
import vcore
import v2_pointwise as V2

T, H, D, ALPHA = 1, 2, 3, 4
MU = V2.mu_constant(1, 2, ['z1', 'z2'], 1)                       # Omega ^ dtau dzb1 dzb2 = 4 d^5x
C0 = V2.heat_edge_c0(1, 2, 4, V2.THEORIES['(2,1)'][5])          # 1/(4 pi^{5/2})
assert MU == 4 and sp.simplify(C0 - 1 / (4 * sp.pi ** sp.Rational(5, 2))) == 0


def sign_of(seq):
    """sign of a permutation of distinct nonnegative integers (inversion count by bitmask)"""
    seen = inv = 0
    for key in seq:
        inv += (seen >> (key + 1)).bit_count()
        seen |= 1 << key
    return -1 if inv & 1 else 1


def fast_pointwise(G, tq, lam):
    """Same quantities as V2.pointwise(G,'(2,1)',tq,lam): list over j of Phi_j*sqrt(U) (sympy)."""
    N, nv = G.ne, G.nv
    m = nv - 1
    n = N - m
    assert D * n == N - 1
    t = [q * q for q in tq]
    B = [[Fr(int(v == a) - int(v == b)) for v in range(m)] for (a, b) in G.edges]
    Lam = [[sum(B[e][v] * B[e][w] / t[e] for e in range(N)) for w in range(m)] for v in range(m)]
    detLam = V2.mat_det(Lam)
    Li = V2.mat_inv(Lam)
    U = detLam
    for x in t:
        U *= x
    yv = []
    for i in range(H):
        phi = [sum(Li[v][w] * lam[w][i] for w in range(m)) for v in range(m)]
        yv.append([sum(B[e][v] * phi[v] for v in range(m)) / t[e] for e in range(N)])
    BLB = [[sum(B[e][v] * Li[v][w] * B[f][w] for v in range(m) for w in range(m)) for f in range(N)]
           for e in range(N)]
    Eww = [[2 * BLB[e][f] / (4 * t[e] * t[f]) for f in range(N)] for e in range(N)]
    minor = {}
    cotrees = []
    full = (1 << N) - 1
    for R in itertools.combinations(range(N), m):
        if not is_tree(R, G.edges, nv):
            continue
        d = V2.mat_det([B[e] for e in R])
        assert d in (1, -1)
        minor[R] = d
        cotrees.append(full ^ sum(1 << e for e in R))
    cotree_set = set(cotrees)
    letters_now = [('O', v, l) for v in range(m) for l in range(2)] + \
                  [('X', a, v) for a in range(D) for v in range(m)]
    letters_ref = [x for v in range(m) for x in ([('O', v, l) for l in range(2)] +
                                                 [('X', a, v) for a in range(D)])]
    pos = {x: i for i, x in enumerate(letters_ref)}
    s2 = sign_of([pos[x] for x in letters_now])
    Phi = []
    nassign = 0
    for j in range(N):
        others = full ^ (1 << j)
        tot = Fr(0)
        cand = [c for c in cotrees if not c >> j & 1]
        for S0m in cand:
            for S1m in cand:
                if S0m & S1m:
                    continue
                S2m = others ^ S0m ^ S1m
                if S2m not in cotree_set:
                    continue
                Ss = tuple(frozenset(e for e in range(N) if X >> e & 1) for X in (S0m, S1m, S2m))
                S0 = Ss[0]
                nassign += 1
                ass = {e: a for a in range(D) for e in Ss[a]}
                word = []
                for e in range(N):
                    for a in range(D):
                        word.append(('t', e) if (e != j and ass[e] == a) else ('X', a, e))
                dts = [x for x in word if x[0] == 't']
                Xs = sorted([x for x in word if x[0] == 'X'], key=lambda x: (x[1], x[2]))
                ps = {x: i for i, x in enumerate(dts + Xs)}
                coef = Fr(sign_of([ps[x] for x in word]))
                for a in range(D):
                    coef *= minor[tuple(e for e in range(N) if e not in Ss[a])]
                coef *= (-1) ** (N - 1)
                mom = Fr(0)
                for mt in V2.matchings(sorted(S0)):
                    pr = Fr(1)
                    for (e, f) in mt:
                        pr *= Eww[e][f]
                    mom += pr
                coef *= mom
                for a in (1, 2):
                    for e in Ss[a]:
                        coef *= ALPHA * yv[a - 1][e]
                tot += coef * s2
        Phi.append(tot)
    const = C0 ** N * MU ** m * (4 * sp.pi) ** sp.Rational(m, 2) * ((ALPHA * sp.pi) ** m) ** H
    rat = Fr(1)
    for e in range(N):
        rat *= Fr(1, 2) / tq[e] * tq[e] / (ALPHA * t[e]) ** H
    rat /= detLam ** H
    vals = [const * sp.Rational(rat.numerator, rat.denominator) * sp.Rational(p.numerator, p.denominator)
            for p in Phi]
    return vals, U, nassign


def is_tree(R, edges, nv):
    parent = list(range(nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for e in R:
        a, b = (find(v) for v in edges[e])
        if a == b:
            return False
        parent[a] = b
    return True


def chains_graph(chains, nv):
    edges = [edge for chain in chains for edge in zip(chain, chain[1:])]
    return htk.Graph(nv, edges), edges


def graphs_n3():
    """Tight (2,1) graphs at n=3: cubic core on 4 vertices + 4 bivalent vertices (root = vertex 7)."""
    out = []
    # K4 core 0..3, bivalent 4..7 on four distinct edges
    out.append(('K4/1111', [[0, 4, 1], [0, 5, 2], [0, 3], [1, 6, 2], [1, 3], [2, 7, 3]], 8))
    # K4 with two bivalents on one edge
    out.append(('K4/22', [[0, 4, 5, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 6, 7, 3]], 8))
    # doubled 4-cycle core: 0=1, 1-2, 2=3, 3-0
    out.append(('C4dd', [[0, 4, 1], [0, 1], [1, 5, 2], [2, 6, 3], [2, 3], [3, 7, 0]], 8))
    return out


def graph_n6():
    """Petersen core 0..9 with four bivalent vertices 10..13 (root 13)."""
    outer = [(i, (i + 1) % 5) for i in range(5)]
    spokes = [(i, i + 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    core = outer + spokes + inner
    sub = {0: 10, 6: 11, 12: 12, 3: 13}
    chains = [[a, sub[k], b] if k in sub else [a, b] for k, (a, b) in enumerate(core)]
    return 'Petersen/4', chains, 14


def run_graph(G, label, n, npts, rng, out, vcore_check=True, v2_check=False, bivalent=None):
    expect = (-1) ** (n * (n - 1) // 2) / (8 * sp.pi ** sp.Rational(5, 2)) ** n
    ratios = set()
    nonzero = 0
    t0 = time.time()
    for p in range(npts):
        tq = [Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(G.ne)]
        if bivalent is None or p % 2 == 0:
            lam = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(H)] for _ in range(G.nv - 1)]
        else:   # physical sources: only on bivalent (external) vertices
            lam = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) if v in bivalent else Fr(0) for _ in range(H)]
                   for v in range(G.nv - 1)]
        vals, U, nass = fast_pointwise(G, tq, lam)
        t = [q * q for q in tq]
        dens = htk.brute.density(G, t, lam, T=1)
        assert dens.expo == 0 and (dens.radicand == U or dens.coeff == 0)
        if v2_check:
            v2vals, U2, Dc2, _ = V2.pointwise(G, '(2,1)', tq, lam)
            assert U2 == U and all(sp.simplify(a - b) == 0 for a, b in zip(v2vals, vals))
        for j in range(G.ne):
            ref = dens.coeff * (-1) ** j * t[j]
            if vcore_check:
                net = vcore.Net(G.nv, G.edges)
                coef, Uv, _ = vcore.density_slice(net, net.cycle_basis(), t, lam, e0=j)
                assert Uv == U and coef == dens.coeff, (label, j, coef, dens.coeff)
            if ref == 0:
                assert vals[j] == 0, (label, j, vals[j])
                ratios.add('0=0')
                continue
            nonzero += 1
            r = sp.nsimplify(sp.simplify(vals[j] / sp.Rational(ref.numerator, ref.denominator)))
            ratios.add(str(r))
            assert sp.simplify(r - expect) == 0, (label, j, r, expect)
    rec = dict(graph=label, n=n, points=npts, facets=G.ne, nonzero_facet_checks=nonzero,
               ratios=sorted(ratios), expected=str(expect), assignments_last_point=nass,
               seconds=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    out.append(rec)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n', type=int, nargs='+', default=[2, 3, 4])
    ap.add_argument('--points', type=int, default=3)
    ap.add_argument('--graphs', type=str, default='all', help='n=4 graph indices, e.g. 0,3,11 or all')
    ap.add_argument('--json', type=str, default=None)
    args = ap.parse_args()
    rng = random.Random(20261207)
    out = []
    if 2 in args.n:
        for pqr in [(1, 3, 3), (2, 2, 3)]:
            G, inter = htk.theta(*pqr)
            run_graph(G, 'theta%s' % (pqr,), 2, args.points, rng, out, v2_check=True)
        run_graph(htk.graph_A(), 'graph_A', 2, args.points, rng, out, v2_check=True)
        run_graph(htk.graph_B(), 'graph_B', 2, args.points, rng, out, v2_check=True)
    if 3 in args.n:
        for label, chains, nv in graphs_n3():
            G, _ = chains_graph(chains, nv)
            run_graph(G, label, 3, args.points, rng, out, bivalent=set(range(4, 7)))
    if 4 in args.n:
        records = json.loads((REPO / 'deepen/o3/higher_orders/four-loop-graphs.json').read_text())
        idx = range(50) if args.graphs == 'all' else [int(x) for x in args.graphs.split(',') if x.strip()]
        for i in idx:
            G, _ = chains_graph(records[i]['chains'], 10)
            run_graph(G, 'four-loop graph %d' % i, 4, args.points, rng, out,
                      v2_check=(i in (0, 3, 11, 39) and args.points <= 2), bivalent={6, 7, 8})
    if 6 in args.n:
        label, chains, nv = graph_n6()
        G, _ = chains_graph(chains, nv)
        run_graph(G, label, 6, args.points, rng, out, vcore_check=False, bivalent={10, 11, 12})
    if args.json:
        Path(args.json).write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
