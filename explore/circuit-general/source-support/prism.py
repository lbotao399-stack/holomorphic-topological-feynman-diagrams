"""Square and pentagon collapses and positive Gaussian moments in core 75."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import prod, factorial
import json
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix

import changing, orders, verify

cases = orders.ROWS
E = cases[75]["edges"]
D = cases[75]["dual"]["edges"]
rim = (1, 2, 3, 6, 4)
check = verify.check


def faces():
    return [[j for j, e in enumerate(D) if i in e] for i in range(7)]


def gauss(G, anchor, insertions):
    # Independent positive two-forest check of grounded inverse entries.
    nodes = [v for v in sorted(G) if v != anchor]
    edges = sorted(G.edges())
    B = Matrix([[int(u == a) - int(v == a) for a in nodes] for u, v in edges])
    t = [Q(1 + 3 * i) for i in range(len(edges))]
    L = B.transpose() * Matrix(
        [[t[i] * v for v in r] for i, r in enumerate(B.tolist())]
    )
    weights = [
        prod(t[k] for k in S)
        for S in combinations(range(len(t)), 6)
        if Matrix([B.tolist()[k] for k in S]).det()
    ]
    check(sum(weights) == L.det(), "Spanning trees")
    # Cofactor expansion with two components and three independent comparisons.
    F = Matrix(6, 6)
    for S in combinations(range(len(t)), 5):
        w = prod(t[j] for j in S)
        G0 = nx.Graph()
        G0.add_nodes_from(G)
        G0.add_edges_from(edges[j] for j in S)
        if nx.number_connected_components(G0) != 2:
            continue
        other = set(nodes) - nx.node_connected_component(G0, anchor)
        for i, j in product(other, repeat=2):
            F[nodes.index(i), nodes.index(j)] += w
    check(
        L * F == L.det() * Matrix([[int(i == j) for i in nodes] for j in nodes]),
        "Two forests",
    )
    # Test a mixed Gaussian moment by two different expansions.
    idx = [nodes.index(a) for a in insertions]
    q = 4

    def pairings(labels):
        if not labels:
            return Q(1)
        (v, c), *rest = labels
        ans = Q(0)
        for j, (u, d) in enumerate(rest):
            if c == d:
                ans += F[v, u] * pairings(rest[:j] + rest[j + 1 :]) / 2
        return ans

    assignments = Counter()
    for cs in product(range(2 * q), repeat=len(idx)):
        norm = []
        seen = {}
        for c in cs:
            norm.append(seen.setdefault(c, len(seen)))
        assignments[tuple(norm)] += 1
    W = sum(
        Q(n) * pairings([(i, c) for i, c in zip(idx, cs) for _ in range(2)])
        for cs, n in assignments.items()
    )
    # det(I-F diag(z))^{-q}, coefficient with distinct formal variables
    # even when several squared norms are taken at one vertex.
    A = [Q(0)] * (1 << len(idx))
    R = A.copy()
    R[0] = Q(1)
    for mask in range(1, len(A)):
        rows = [i for j, i in enumerate(idx) if (mask >> j) & 1]
        A[mask] = (-1) ** (len(rows) + 1) * Matrix(
            [[F[i, j] for j in rows] for i in rows]
        ).det()
    value = Q(0)
    for m in range(1, len(idx) + 1):
        from math import comb

        R = [
            sum((A[k] * R[n ^ k] for k in range(1, n + 1) if k & n == k), Q(0))
            for n in range(len(A))
        ]
        value += comb(q + m - 1, m) * R[-1]
    check(value == W and W > 0, "Gaussian moment")
    return dict(
        trees=len(weights), insertions=insertions, moment=str(W / L.det() ** len(idx))
    )


def omissions():
    rows = []
    for length in range(1, 5):
        for deleted in combinations(rim, length):
            G = nx.Graph(D)
            G.remove_edges_from([(5, j) for j in deleted])
            if G.degree(5) == 1:
                rows.append(dict(missing=deleted, bridge=True))
                continue
            old = [
                i
                for i in (34, 54)
                if nx.is_isomorphic(G, nx.Graph(cases[i]["dual"]["edges"]))
            ]
            info = changing.scan(G)
            if old:
                (i,) = old
                check(i in orders.ORDERS, "Known order")
                bound = len(cases[i]["edges"]) - 4
                witness = next(
                    nx.isomorphism.GraphMatcher(
                        G, nx.Graph(cases[i]["dual"]["edges"])
                    ).isomorphisms_iter()
                )
                proof = dict(ordered=i, renaming=[witness[i] for i in range(7)])
            else:
                bound = info["weight"]
                proof = dict(changing=info)
            check(bound <= 10, "Weight")
            test = gauss(G, 5, [0, *deleted])
            rows.append(dict(missing=deleted, weight=bound, proof=proof, gaussian=test))
    return rows


def build(i, j, k):
    edges = []
    paths = []
    p = 10
    for a, (u, v) in enumerate(E):
        chain = [u]
        for e in (i, i, j, k):
            if e == a:
                chain.append(p)
                p += 1
        chain.append(v)
        paths.append(list(range(len(edges), len(edges) + len(chain) - 1)))
        edges.extend(zip(chain, chain[1:]))
    return edges, paths


def sample(h, g, i, j, k, interpolate):
    edges, paths = build(i, j, k)
    B = verify.incidence(edges)
    A = Matrix([[int(v == s) for s in (10, 11, 12)] for v in range(13)])
    F = B * (B.transpose() * B).inv() * A
    t = [Q(1 + e) for e in range(19)]
    D0, U, Y = verify.solve(edges, t, F.tolist())
    X = Matrix(
        [
            r[1:]
            for r in verify.volume(verify.metric(edges, t, F.tolist())[0], Y).tolist()
        ]
    )
    a = set(E[i]) & set(E[j]) & set(E[k])
    check((D0 == 0) == bool(a), "Chart")
    rec = dict(
        hub=h, square=g, split=[i, j, k], U=str(U), density=str(D0), rank=X.rank()
    )
    if a or not interpolate:
        return rec
    scales = []
    for root in (h, g):
        S = [e for u in faces()[root] for e in paths[u]]
        nodes = set(v for u in S for v in edges[u])
        check(
            len(S) == len(nodes) and len(nodes & set(range(10, 14))) == 3,
            "Facial supports",
        )
        vals = []
        grid = []
        for z in range(1, 37):
            times = [v * (z if u in S else 1) for u, v in enumerate(t)]
            P, T, _ = verify.solve(edges, times, F.tolist())
            vals.append([P * T**9])
            grid.append([z**a for a in range(36)])
        poly = Matrix(grid).solve(Matrix(vals))
        support = [w + len(S) for w in range(36) if poly[w, 0]]
        check(min(support) >= 19, "Collapse")
        times = [v * (41 if u in S else 1) for u, v in enumerate(t)]
        P, T, _ = verify.solve(edges, times, F.tolist())
        check(
            P * T**9 == sum(poly[j, 0] * 41**j for j in range(36)), "Independent sample"
        )
        scales.append(
            dict(
                face=root,
                edges=S,
                powers=support,
                sha256=verify.digest([str(u[0]) for u in poly.tolist()]),
            )
        )
    rec.update(scales=scales)
    return rec


def main():
    labels = faces()
    check(
        all(
            nx.is_isomorphic(nx.Graph([E[j] for j in row]), nx.cycle_graph(len(row)))
            for row in labels
        ),
        "Boundary cycles",
    )
    geometries = []
    for i, e in enumerate(D):
        if not set(e) & {0, 5}:
            continue
        (h,) = set(e) & {0, 5}
        (g,) = set(e) - {0, 5}
        for j, k in product(labels[h], labels[g]):
            if i != j and i != k:
                geometries.append(sample(h, g, i, j, k, i == 1))
    check(
        len(geometries) == 120 and sum(t["density"] != "0" for t in geometries) == 100,
        "All placements",
    )
    rows = omissions()
    check(len(rows) == 30, "Missing subsets")
    return dict(faces=labels, missing=rows, placements=geometries)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
