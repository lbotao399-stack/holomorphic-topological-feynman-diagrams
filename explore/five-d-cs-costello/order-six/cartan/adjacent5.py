"""Five length integrations avoiding all 149 marked square roots, core by core."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
import json
import sympy as sp
from flint import fmpq as Q, nmod_mat
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
import adjacent
from fold import P, HERE, point, marked_groups
from four_lengths import pencil


def affine(rep, xedge, yedge):
    trees = []
    for cut in combinations(range(12), 5):
        g = nx.Graph([e for j, e in enumerate(rep) if j not in cut])
        if nx.is_tree(g):
            trees.append((sum(1 << j for j in cut), prod(j + 1 for j in cut)))

    def table(y):
        rows = [(m, w // (yedge + 1) * y if m >> yedge & 1 else w) for m, w in trees]
        return sp.Matrix(pencil(rows, [0, 1, 2], xedge))

    y = sp.symbols("y")
    intercept = table(0)
    slope = table(1) - intercept
    assert min(intercept) > 0 and min(slope) >= 0
    assert slope[1, 0] == slope[1, 3] == slope[1, 4] == 0
    assert slope[1, 2] == slope[0, 0] == intercept[1, 0]
    M = intercept + y * slope
    A, C, *B = [M[:, i] for i in range(5)]
    D = [sum(B, sp.zeros(2, 1)) - b for b in B]

    def det(a, b):
        return sp.expand(a[0] * b[1] - a[1] * b[0])

    def branch(t):
        return adjacent.squareclass(t, y)

    def root(a, b):
        return branch(det(a, b) / b[1])

    pencils = [A, C, *B, *D]
    assert all(det(u, v) != 0 for u, v in combinations(pencils, 2))
    assert all(not branch(det(A, d)) for d in D)
    w, z = branch(A[0]), branch(C[0])
    transport = []
    for i, b in enumerate(B):
        p = root(A, b)
        modes = []
        for j, d in enumerate([*D, A]):
            if i == j:
                continue
            q = w if j == 3 else root(C, d)
            if j < 3:
                assert q == branch(d[1])
            assert max(adjacent.size(t, y) for t in (p, p ^ q, q ^ z)) <= 4
            g = adjacent.genus([p, q, z], y)
            assert g <= (5 if i == 0 else 1)
            modes.append(g)
        transport.append(modes)
    elementary = [adjacent.genus([root(C, r), z], y) for r in [A, *B, *D]]
    assert max(elementary) <= 2
    return dict(
        trees=len(trees),
        constant=intercept.tolist(),
        linear=slope.tolist(),
        transport=transport,
        remainder=elementary,
    )


def evaluate(k, rep, entries):
    assert k in [0, 1, 2]
    pair = [j for j, e in enumerate(rep) if 5 in e and 0 not in e]
    chosen = [0, 1, 2, *pair]
    assert len(pair) == 2 and rep[0] == (0, 5) and all(0 in rep[e] for e in chosen[:3])
    graph = nx.Graph(rep)
    symmetries = sorted(
        (
            tuple(rep.index(tuple(sorted([w[a], w[b]]))) for a, b in rep),
            tuple(w[j] for j in range(8)),
        )
        for w in GraphMatcher(graph, graph).isomorphisms_iter()
    )
    counts = Counter()
    sums = [[Q(0)] * 3 for n in range(3)]
    for r, _, initial, _, edge, _ in entries:
        perm, w = next((perm, w) for perm, w in symmetries if perm[edge] not in chosen)
        counts[perm[edge]] += 1
        h = {v: w[i] for v, i in initial.items()}
        for n in range(3):
            T = [
                Q(
                    2
                    + (
                        (37 * j * j + 19 * n * j + 31 * k + 11 * j + 71 * n + 23) ** 3
                        % 17
                    )
                )
                ** 2
                for j in range(12)
            ]
            values, U = point(r, rep, h, T)
            sums[n] = [a + b for a, b in zip(sums[n], values)]
    rows = [[int(v.p) * pow(int(v.q), -1, P) % P for v in s] for s in sums]
    rank = nmod_mat(rows, P).rank()
    assert rank == 2 + (k == 1)
    return dict(
        total=len(entries),
        integrated=chosen,
        marked=dict(sorted(counts.items())),
        rank=rank,
        rows=rows,
        pencils=affine(rep, *pair),
    )


def main(path):
    from hashlib import sha256

    raw = Path(path).read_bytes()
    fold = json.loads((HERE / "fold.json").read_bytes())
    assert sha256(raw).hexdigest() == fold["outputs_sha256"]
    five = [r for line in raw.splitlines() if isinstance((r := json.loads(line)), dict)]
    reps, groups = marked_groups(five)
    rows = {k: evaluate(k, reps[k], groups[k]) for k in [0, 1, 2]}
    final = fold["five"]["3"]
    assert not set(map(int, final["marked"])) & set(final["integrate"])
    terms = sum(r["total"] for r in rows.values()) + final["total"]
    ranks = sum(r["rank"] for r in rows.values()) + final["rank"]
    assert terms == 149 and ranks == 10
    return dict(cores=rows, retained=3, terms=terms, rank=ranks, dimension=6)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    print(json.dumps(main(parser.parse_args().path), indent=2, default=int))
