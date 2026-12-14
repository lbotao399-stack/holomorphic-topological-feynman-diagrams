"""Cycle-coordinate check of core 75 and new scalar orders for heavy squares."""

from collections import Counter
from pathlib import Path
from itertools import product, combinations
import json, runpy, sys
from flint import fmpz_mpoly_ctx, nmod_mat
import networkx as nx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/circuit-general/source-support"
sys.path.insert(0, str(ROOT))
import orders, changing

cycles = runpy.run_path(str(HERE / "2026-12-13-universal-frame.py"))["cycles"]
case = orders.ROWS[75]
D = case["dual"]["edges"]
G = case["edges"]
rim = (1, 2, 3, 6, 4)
p = 1000000007


def adjacent():
    edges = [e for e in D if 0 not in e or sum(e) not in [1, 2]] + [[0, 5]]
    order = [0, 3, 6, 5, 1, 7, 10, 2, 9, 4, 13, 8, 12, 11]
    n = len(edges)
    ctx = fmpz_mpoly_ctx.get(tuple(f"x{j}" for j in range(n)))
    X = ctx.gens()
    U = ctx.from_dict({k: 1 for k in orders.complements(edges)})
    assert U.total_degree() == 8
    terms, star = orders.star(U, edges, order, X)
    P = [U]
    L = set()
    steps = []
    for i, j in enumerate(order[:-1]):
        scales = orders.scales(P, j, X[j], order[i + 1 :])
        steps.append(
            dict(
                divisors=len(P),
                pairs=len(L),
                signs=scales,
                digest=orders.digest([orders.polynomial_data(P), sorted(L)]),
            )
        )
        P, L = orders.divide(P, L, j, X[j])
        if i == 2:
            for item in terms:
                assert all(
                    len(g) == 1 or g in P or -g in P for g, k in item.factor()[1]
                )
    assert not P and not L
    return dict(
        edges=edges, order=order, star=star, trees=len(U), weight=10, steps=steps
    )


def rim_inversion():
    out = []
    for count in (3, 4):
        for missing in combinations(rim[1:], count):
            g = nx.Graph(D)
            g.remove_node(1)
            g.add_edges_from((1, v) for v in range(7) if v != 1 and v not in missing)
            witness = changing.scan(g)
            assert witness and witness["weight"] <= 9
            out.append(dict(missing=missing, graph=sorted(g.edges()), witness=witness))
    return out


def controls():
    out = []
    for q, powers in [
        (4, [1, 2, 3, 2, 1, 3, 1, 3, 1, 1, 1, 2, 1, 1, 1]),
        (5, [1, 2, 4, 4, 2, 4, 1, 2, 1, 1, 1, 4, 1, 1, 1]),
        (8, [1, 2, 7, 2, 1, 7, 1, 7, 1, 1, 4, 7, 1, 5, 1]),
    ]:
        assert sum(powers) == 6 * q
        sums = [sum(x for x, e in zip(powers, D) if i in e) for i in range(7)]
        assert sums[0] < 2 * q and sums[5] < 2 * q
        slack = min(
            q * (m - 1) - sum(x for x, e in zip(powers, D) if set(e) <= set(S))
            for m in range(2, 7)
            for S in combinations(range(7), m)
        )
        assert slack > 0
        out.append(dict(level=q, powers=powers, sums=sums, min_slack=slack))
    return out


def make(i, j, k):
    E = []
    path = []
    for h, (a, b) in enumerate(G):
        nodes = [a, *[w for w, v in enumerate([i, i, j, k], 10) if h == v], b]
        path.append(list(range(len(E), len(E) + len(nodes) - 1)))
        E.extend(zip(nodes, nodes[1:]))
    B, C = cycles(E)
    F = [[0] * 3 for _ in E]
    for u in range(3):
        way = nx.shortest_path(nx.Graph(E), 10 + u, 13)
        for a, b in zip(way, way[1:]):
            if (a, b) in E:
                F[E.index((a, b))][u] = 1
            else:
                F[E.index((b, a))][u] = -1
    return path, nmod_mat([[int(x) for x in r] for r in C.tolist()], p), nmod_mat(F, p)


def test(i, j, k, face, grid):
    paths, C, F = make(i, j, k)
    rows = [[int(x) for x in r] for r in C.tolist()]
    controls = []
    for scale in [None, *face]:
        S = set(t for a, e in enumerate(D) if scale in e for t in paths[a])
        vals = []
        for z in (range(1, 37) if S else (1,)):
            t = [(e + 1) * (z if e in S else 1) for e in range(19)]
            H = nmod_mat([[x * y for x, y in zip(r, t)] for r in rows], p)
            M = H * C.transpose()
            U = int(M.det())
            Y = (F - C.transpose() * M.inv() * H * F).tolist()
            V = nmod_mat(
                [
                    [int(a) * int(b[c]) for a, b in zip(r[1:], Y[1:])]
                    for c in range(3)
                    for r in rows
                ],
                p,
            )
            values = int(V.det()) * pow(U, 6, p) * pow(t[0], -1, p) % p
            vals.append([values])
        if not S:
            rank = V.rank()
            if rank < 18:
                return rank, []
        else:
            coeff = (grid * nmod_mat(vals, p)).tolist()
            support = [u + len(S) for u, (x,) in enumerate(coeff) if x]
            assert min(support) >= 19
            controls.append(support)
    return rank, controls


def placements():
    grid = nmod_mat([[pow(z, u, p) for u in range(36)] for z in range(1, 37)], p).inv()
    out = {}
    for kind in ("old", "square"):
        stats = Counter()
        powers = Counter()
        data = []
        for i, (a, b) in enumerate(D):
            if (a in rim and b in rim) != (kind == "square"):
                continue
            for j, k in product(
                *[[u for u, e in enumerate(D) if u != i and v in e] for v in (a, b)]
            ):
                r, checks = test(i, j, k, (a, b), grid)
                assert r == (14 if set(G[i]) & set(G[j]) & set(G[k]) else 18)
                stats[r] += 1
                for s in checks:
                    powers[min(s)] += 1
                data.append([i, j, k, r, checks])
        out[kind] = dict(ranks=stats, minima=powers, profiles=orders.digest(data))
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                prime=p,
                placements=placements(),
                rim=rim_inversion(),
                controls=controls(),
                adjacent=adjacent(),
            ),
            sort_keys=True,
            indent=1,
        )
    )
