"""Three-edge loaded triangle. Exact coefficient ranks with an arbitrary symmetric response."""

from collections import defaultdict
from math import prod

import json
from pathlib import Path

from flint import fmpz_mpoly_ctx, fmpz_mat
import networkx as nx
from verify_20261213_bulk3_angular import DATA, check, digest


def polynomial():
    C = fmpz_mpoly_ctx.get(tuple("xyztabcdefghij"))
    x, y, z, t, a, b, c, d, e, f, g, h, i, j = C.gens()
    one = C.constant(1)
    zero = C.constant(0)
    E = [[one, zero, zero], [zero, one, zero], [zero, zero, one]]
    F = [[1 - x, x, zero], [zero, 1 - y, y], [z, zero, 1 - z]]
    D = (1 - x) * (1 - y) * (1 - z) + x * y * z

    def adj(i, j):
        u, v = sorted({0, 1, 2} - {i})
        r, s = sorted({0, 1, 2} - {j})
        return (-1) ** (i + j) * (F[r][u] * F[s][v] - F[r][v] * F[s][u])

    G = [[adj(i, j) for i in range(3)] for j in range(3)]
    check(
        all(
            sum(u * v for u, v in zip(row, G[k])) == D * E[l][k]
            for l, row in enumerate(F)
            for k in range(3)
        ),
        "Adjugate",
    )
    check(all(sum(row) == one for row in F), "Remaining pin")
    H = [[a, b, c], [b, d, e], [c, e, zero]]
    Z = [i, j, -i - j]
    Y = [
        [w * (H[l][k] - H[(l + 1) % 3][k] + t * Z[l]) for k in range(3)]
        for l, w in enumerate([f, g, h])
    ]
    R = [[E[l][k] - Y[l][k] + Y[l - 1][k] for k in range(3)] for l in range(3)]

    def det(u, v, w):
        return sum(u[k] * (v[k - 2] * w[k - 1] - v[k - 1] * w[k - 2]) for k in range(3))

    left = prod(det(Y[l], G[l], R[l]) for l in range(3))
    right = prod(det(Y[l], G[l], R[(l + 1) % 3]) for l in range(3))
    return left - right, t


def rank(polys):
    rows = []
    for p in polys:
        terms = defaultdict(dict)
        for u, coef in p.terms():
            terms[tuple(map(int, u[4:]))][tuple(map(int, u[:4]))] = int(coef)
        rows.extend(terms[k] for k in sorted(terms))
    cols = sorted(set().union(*rows))
    vectors = [[r.get(k, 0) for k in cols] for r in rows]
    rank = fmpz_mat(vectors).rank()
    return dict(
        rows=len(rows), columns=len(cols), rank=rank, sha256=digest([cols, vectors])
    )


def layout(i):
    data = DATA[i]
    labels = data["S0"]
    graph = nx.Graph(data["edges"])
    core = graph.subgraph(range(8)).copy()
    pins = [tuple(sorted(graph[v])) for v in labels]
    check(len(pins) == 4 and all(len(e) == 2 and max(e) < 8 for e in pins), "Chains")
    core.add_edges_from(pins)
    check(
        core.number_of_edges() == 12 and all(core.degree(v) == 3 for v in core),
        "Compressed graph",
    )
    (triangle,) = nx.cycle_basis(nx.Graph(pins))
    check(len(triangle) == 3, "Triangle")
    side = core.subgraph(set(core) - set(triangle))
    check(
        nx.is_connected(side) and len(side) == 5 and side.number_of_edges() == 6,
        "Interior loops",
    )
    ends = sorted(w for u in triangle for w in core[u] if w not in triangle)
    check(len(set(ends)) == 3, "Spokes")
    (pair,) = [p for p in pins if set(p) <= set(side)]
    meet = sorted(set(pair) & set(ends))
    expected = 56 if meet else 73
    return dict(
        index=i,
        triangle=sorted(triangle),
        spokes=ends,
        other=pair,
        common=meet,
        expected=expected,
    )


def main():
    A, t = polynomial()
    fixed = rank([t * A])
    ordinary = rank([A, t * A])
    check((fixed["rank"], ordinary["rank"]) == (56, 73), "Exact ranks")
    cases = [layout(i) for i in (72, 181, 278)]
    lower = json.loads(
        Path(__file__).with_name("2026-12-13-share-ranks.json").read_bytes()
    )["modular"]["computed"]
    check(all(r["expected"] == lower[r["index"]] for r in cases), "Grounded witnesses")
    return dict(terms=len(A), fixed=fixed, ordinary=ordinary, cases=cases)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
