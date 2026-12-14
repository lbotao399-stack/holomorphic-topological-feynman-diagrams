"""Graph, sector, curvature and sharpness checks over the rationals."""

from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial, prod
from random import Random
import json

from flint import fmpq as Q, fmpq_mat as Mat
import networkx as nx


def census():
    # Order: internal vertices, then A,B. Quotient by internal permutations
    # and simultaneous exchange of the two distinguished vertices.
    for n, E in [(1, 2), (2, 3), (3, 5), (4, 6), (5, 8)]:
        out = set()
        for g in nx.graph_atlas_g():
            if len(g) != n + 2 or g.size() != E or not nx.is_connected(g):
                continue
            edges = list(g.edges())
            for ends in combinations(g, 2):

                def labels():
                    for inner in permutations(set(g) - set(ends)):
                        for pair in [ends, ends[::-1]]:
                            order = inner + pair
                            yield tuple(
                                sorted(
                                    tuple(sorted((order.index(i), order.index(j))))
                                    for i, j in edges
                                )
                            )

                out.add(min(labels()))
        yield n, sorted(out)


def laplacian(n, edges, t):
    D = Mat([[int(j == b) - int(j == a) for j in range(n + 2)] for a, b in edges])
    W = Mat([[Q(int(i == j), s) for j in range(len(edges))] for i, s in enumerate(t)])
    L = D.transpose() * W * D
    M = Mat([[L[i, j] for j in range(n)] for i in range(n)])
    C = M.inv()
    U = M.det() * prod(t)
    U0 = Mat(
        [[L[i, j] for j in range(n + 2) if j != n] for i in range(n + 2) if i != n]
    ).det() * prod(t)
    v = C * Mat([[-L[i, n + 1]] for i in range(n)])
    I = (W * D * Mat(v.tolist() + [[0], [1]])) * (U / U0)
    J = W * Mat([row[:n] for row in D.tolist()]) * C
    return (
        U0,
        U,
        [row[0] for row in I.tolist()],
        J.tolist(),
        [row[0] for row in v.tolist()],
    )


def count(n, edges, mask):
    colors = list(range(n + 2))
    redundant = 0
    for e, (a, b) in enumerate(edges):
        if mask >> e & 1:
            if colors[a] == colors[b]:
                redundant += 1
            else:
                colors = [colors[a] if c == colors[b] else c for c in colors]
    return redundant, int(colors[n] == colors[n + 1])


def tables(n, edges, t):
    E = len(edges)
    flags = [count(n, edges, mask) for mask in range(1 << E)]
    trees, forests = [], []
    for mask, (cycles, conn) in enumerate(flags):
        if cycles or mask.bit_count() != n + conn:
            continue
        # A spanning tree or a spanning two-forest separating A,B.
        adj = [[] for _ in range(n + 2)]
        for e, (a, b) in enumerate(edges):
            if mask >> e & 1:
                adj[a].append((b, e, 1))
                adj[b].append((a, e, -1))
        root = {}
        path = {}
        for z in (n, n + 1):
            if z in root:
                continue
            root[z] = z
            path[z] = [0] * E
            todo = [z]
            while todo:
                a = todo.pop()
                for b, e, sign in adj[a]:
                    if b not in root:
                        root[b] = z
                        path[b] = path[a][:]
                        path[b][e] = sign
                        todo.append(b)
        row = (
            path[n + 1]
            if conn
            else [path[i][e] for e in range(E) for i in range(n)]
            + [int(root[i] == n + 1) for i in range(n)]
        )
        weight = prod(s for e, s in enumerate(t) if not (mask >> e & 1))
        (trees if conn else forests).append((mask, weight, row))

    def average(table, prefix, rank):
        rows = [
            (w, row) for mask, w, row in table if (mask & prefix).bit_count() == rank
        ]
        total = sum(w for w, _ in rows)
        return total, [
            Q(sum(w * row[i] for w, row in rows), total) for i in range(len(rows[0][1]))
        ]

    def data(prefix):
        loops, connected = flags[prefix]
        rank = prefix.bit_count() - loops
        U0, I = average(trees, prefix, rank)
        U, row = average(forests, prefix, rank - connected)
        return U0, U, I, [row[i * n : (i + 1) * n] for i in range(E)], row[-n:]

    return flags, data


def exterior(n, edges, I, J, g, N, y, a, b, marks):
    # Full 3E+r square determinant before coefficient extraction.
    E = len(edges)
    M = []
    for e, (u, v) in enumerate(edges):
        for i in range(3):
            row = [0] * (E + 3 * n + 1)
            row[e] = y * N[i] * I[e] + sum(J[e][j] * g[j][i] for j in range(n))
            for w, s in [(u, -1), (v, 1)]:
                if w < n:
                    row[E + 3 * w + i] = s
                else:
                    row[-1] += s * (a if w == n else b)[i]
            M.append(row)
    for vertex, chi in marks:
        row = [0] * (E + 3 * n + 1)
        row[E + 3 * vertex : E + 3 * vertex + 3] = chi
        M.append(row)
    return Mat(M).det()


def check_sectors():
    rng = Random(4206)
    result = {}
    for n, graphs in census():
        checks = Counter()
        E = len(graphs[0])
        r = 3 * n + 1 - 2 * E
        ell = E - n - 1
        for edges in graphs:
            t = rng.sample(range(1, 32), E)
            flags, data = tables(n, edges, t)
            ground = laplacian(n, edges, t)
            assert data(0) == ground
            checks["graphs"] += 1

            def vector():
                return [rng.randint(-6, 6) for _ in range(3)]

            g = [vector() for _ in range(n)]
            marks = [(i, vector()) for i in range(r)]
            N = vector()
            for d in range(1 - r, 2):
                a, b = (vector(), vector())
                if d == 1:
                    a = [0] * 3
                else:
                    b = a

                def test(net, y):
                    return exterior(n, edges, net[2], net[3], g, N, y, a, b, marks)

                beta = [
                    m.bit_count() - 3 * c - (3 - d) * k
                    for m, (c, k) in enumerate(flags)
                ]
                bad = any(beta[m] < 1 - flags[m][1] for m in range(1, 1 << E))
                if bad:
                    assert test(ground, 2) == 0
                    checks["excluded"] += 1
                    continue
                sat = [m for m in range(1, 1 << E) if beta[m] == 0]
                vals = [test(ground, y) for y in range(E + 1)]
                if any(vals):
                    checks["nonzero"] += 1
                if sat:
                    assert not vals[0]
                    checks["zero_constant"] += 1
                if r + d == 1:
                    for _ in range(ell + 2):
                        vals = [z - w for z, w in zip(vals[1:], vals)]
                    assert not any(vals)
                    checks["full_degree"] += 1
                for m in sat:
                    if any(m != j and m & j == m for j in sat):
                        face = data(m)
                        assert not any(test(face, y) for y in range(E + 1))
                        checks["nested_faces"] += 1
        result[f"vertices_{n}_edges_{E}"] = dict(checks)
    return result


def branches():
    degrees, derivatives = 0, 0
    unit = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for r in (0, 1):
        for ell in range(7):
            n = 2 * ell + 1 + r
            edges = []
            g = []
            lengths = []
            t = []
            for j in range(ell + 1):
                start = len(g)
                if j or r:
                    g.extend(unit[1:])
                else:
                    g.append(unit[2])
                path = [n, *range(start, len(g)), n + 1]
                edges.extend(zip(path, path[1:]))
                start_t = len(t)
                t.extend(1 + i**2 + 3 * i for i in range(start_t, len(edges)))
                lengths.append(sum(t[start_t:]))
            U0, U, I, J, v = laplacian(n, edges, t)
            assert U == prod(lengths)
            assert U0 == sum(U / L for L in lengths)
            a, b, marks = (
                (unit[0], unit[0], [(0, unit[0])]) if r else ([0] * 3, unit[1], [])
            )
            for y in range(len(edges) + 1):
                value = exterior(n, edges, I, J, g, unit[0], y, a, b, marks)
                assert value == prod(y * U / (U0 * L) for L in lengths)
                degrees += 1
            # Split k derivatives amongst the branches. Each scale integral
            # contributes Gamma(b_i+k_i) and its own simplex volume.
            weights = [1] * ell + [2 - r]
            deg = 18
            coeff = [Q(1)] + [Q(0)] * deg
            for h in weights:
                coeff = [
                    sum(
                        coeff[k - j]
                        * Q(factorial(h + j - 1), factorial(j) * factorial(3 - h))
                        for j in range(k + 1)
                    )
                    for k in range(deg + 1)
                ]
            for k, x in enumerate(coeff):
                assert x * factorial(k) == Q(
                    prod(range(sum(weights), sum(weights) + k)), 2 ** (ell + r)
                )
                derivatives += 1
    return {"determinants": degrees, "integrated_jets": derivatives}


if __name__ == "__main__":
    print(
        json.dumps(
            {"sectors": check_sectors(), "parallel": branches()},
            indent=2,
            sort_keys=True,
        )
    )
