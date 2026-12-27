"""Spanning-tree area support and planar completions on the soft graph lists."""

import sys
from collections import Counter
from itertools import combinations, pairwise
from pathlib import Path

import networkx as nx
from flint import fmpq, fmpq_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_support as h


def check(edges, times, marks):
    """Ground one vertex and solve both resistor problems at once."""
    cols = len(edges)
    n = 1 + max(max(e) for e in edges)
    b = fmpq_mat(n - 1, cols)
    for i, (u, v) in enumerate(edges):
        if u != n - 1:
            b[u, i] = 1
        if v != n - 1:
            b[v, i] = -1
    source = fmpq_mat(n - 1, 2)
    flags = [[] for _ in range(n)]
    for i, v in enumerate(marks):
        f = ((1, 0), (0, 1), (-1, -1))[i]
        flags[v].append(f)
        if v != n - 1:
            source[v, 0], source[v, 1] = f
    w = b.transpose()
    for i, t in enumerate(times):
        for j in range(n - 1):
            w[i, j] /= t
    flow = w * (b * w).solve(source)
    assert b * flow == source
    for i, (p, q) in enumerate(edges):
        a, c = flow[i, 0], flow[i, 1]
        flags[p].append((-a, -c))
        flags[q].append((a, c))
    areas = []
    for f in flags:
        (x, y), (z, t), (p, q) = f
        assert x + z + p == y + t + q == 0
        areas.append(x * t - y * z)
    return areas


def trees(edges, times, marks):
    """Verify the simultaneous three-flag minors with one common tree measure."""
    n = 1 + max(max(e) for e in edges)
    total = [0] * n
    mass = count = 0
    for cut in combinations(range(len(edges)), len(edges) - n + 1):
        g = nx.Graph([e for j, e in enumerate(edges) if j not in cut])
        if len(g) != n or not nx.is_tree(g):
            continue
        tree_times = [0] * len(edges)
        weight = 1
        for j in cut:
            tree_times[j] = 1
            weight *= times[j]
        flags = [[] for _ in range(n)]
        for v, f in zip(marks, ((1, 0), (0, 1), (-1, -1)), strict=True):
            flags[v].append(f)
        flows = [
            set(pairwise(path))
            for path in (nx.shortest_path(g, v, marks[2]) for v in marks[:2])
        ]
        for (p, q), zero in zip(edges, tree_times, strict=True):
            a, b = (int((p, q) in path) - int((q, p) in path) for path in flows)
            if zero:
                assert not a and not b
            flags[p].append((-a, -b))
            flags[q].append((a, b))
        areas = [a * d - b * c for (a, b), (c, d), _ in flags]
        assert sum(map(abs, areas)) == 1
        total = [x + weight * y for x, y in zip(total, areas, strict=True)]
        mass += weight
        count += 1
    assert mass and [fmpq(x, mass) for x in total] == check(edges, times, marks)
    return count


def main():
    examples = [
        [(0, 1), (0, 2), (2, 1), (0, 3), (3, 4), (4, 1)],
        [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)],
    ]
    for loops, rows in (
        (2, examples),
        (4, [e for _, e, _ in h.soft_sites.census()]),
        (6, list(h.six())),
    ):
        stats = Counter()
        active = []
        checked = 0
        for i, edges in enumerate(rows):
            g = nx.Graph(edges)
            assert g.size() == len(edges)
            marks = sorted(v for v, d in g.degree if d == 2)
            assert len(marks) == 3
            g.add_edges_from((v, 2 * loops + 1) for v in marks)
            assert all(d == 3 for _, d in g.degree)
            planar = nx.check_planarity(g)[0]
            times = [1 + j for j in range(len(edges))]
            if loops <= 4:
                checked += trees(edges, times, marks)
            for lengths in (times, [1] * len(edges)):
                areas = check(edges, lengths, marks)
                norm = sum(map(abs, areas))
                assert norm <= 1 and (norm == 1) == planar
                if planar:
                    assert all(areas)
            parts = h.pieces(edges, loops)
            vertex = sum(1 + int(c == "2") for c in parts) <= 2
            stats[parts, planar, vertex] += 1
            if planar and vertex:
                active.append(i)
        print("loops", loops, "rows", len(rows), "trees", checked)
        print("pieces | all | planar | planar and vertex allowed")
        for part in sorted({k[0] for k in stats}, reverse=True):
            print(
                part,
                sum(v for k, v in stats.items() if k[0] == part),
                stats[part, True, False] + stats[part, True, True],
                stats[part, True, True],
            )
        print("all", len(rows), sum(v for k, v in stats.items() if k[1]), len(active))
        print("eligible", *active, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
