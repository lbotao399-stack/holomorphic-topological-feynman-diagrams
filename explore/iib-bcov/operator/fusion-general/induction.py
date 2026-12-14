"""Primary graph cofactors, signs up to common orientation and exact soft tests."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path
from random import Random
from hashlib import sha256
import sys, json
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "code"))
from htk.graph import Graph, theta, polygon
from htk.brute import potentials, currents


def det(rows):
    return int(fmpz_mat(rows).det()) if rows else 1


def minor(matrix, j):
    return (-1) ** j * det([row[:j] + row[j + 1 :] for row in matrix])


def vector_sum(rows):
    return [sum(x) for x in zip(*rows)] if rows else [0] * 5


def scale(row, x):
    return [v * x for v in row]


def transfer(a, b, t):
    return vector_sum([a, scale(b, t)])


def trace(p):
    # -2987228160 P with P the seven-wave polynomial.
    assert len(p) == 7 and not any(vector_sum(p))
    c = [(-1) ** j * det(p[:j] + p[j + 1 : 6]) for j in range(6)] + [0]
    a = [7 * x - sum(c) for x in c]
    return 31 * sum(x * x for x in a) ** 2 - 42 * sum(x**4 for x in a)


def subdivide(v, links, lengths):
    edges = []
    for (a, b), n in zip(links, lengths, strict=True):
        for _ in range(n - 1):
            edges.append((a, v))
            a = v
            v += 1
        edges.append((a, b))
    return Graph(v, edges)


def check(graph):
    h = graph.loops
    g = h + 4
    assert (graph.ne, graph.nv) == (5 * h + 1, 4 * h + 2)
    rng = Random(61039 + h)
    B = graph.incidence()
    C = graph.cycle_matrix() if h else []
    t = [rng.randrange(1, 7) for _ in graph.edges]
    dimension = range(5)
    vertices = range(graph.nv)
    labels = [
        v
        for v in vertices
        for _ in range((7 if v < 2 else 3) - sum(v in e for e in graph.edges))
    ]
    assert len(labels) == 2 * g + 4
    p = [[rng.randrange(-4, 5) for i in dimension] for _ in labels[:-1]]
    p.append(scale(vector_sum(p), -1))

    def solve(p):
        lam = [
            vector_sum([row for row, v in zip(p, labels) if v == j]) for j in vertices
        ]
        phi = potentials(graph, t, lam[:-1])
        y = currents(graph, t, lam[:-1])
        return phi, y

    original_phi, original_y = solve(p)
    D = lcm(*(z.denominator for r in original_y for z in r))
    p = [scale(r, D) for r in p]

    def integer_flows(p):
        phi, y = solve(p)
        assert all(z.denominator == 1 for r in phi + y for z in r)
        return [[int(z) for z in r] for r in phi], [[int(z) for z in r] for r in y]

    phi, y = integer_flows(p)

    def coefficient(y):
        mat = [[edge[i] * x for edge, x in zip(y, row)] for i in dimension for row in C]
        return [Q(minor(mat, j), d) for j, d in enumerate(t)]

    co = coefficient(y)
    assert len(set(co)) == 1 and co[0]
    # The augmented matrix for the original trace coordinates.
    big = []
    for j, row in enumerate(B):
        for i in dimension:
            big.append(
                [int(i == k) * z for z in row for k in dimension]
                + [int(j == e) * y[e][i] for e in range(graph.ne)]
            )
    null = sum(phi[:-1], []) + [-a for a in t]
    full = [Q(minor(big, j)) for j in range(len(null))]
    assert full[-1] and abs(full[-1] / t[-1]) == abs(co[0])
    assert full == scale(null, full[-1] / null[-1])

    def arguments(p, y, v):
        return [row for j, row in enumerate(p) if labels[j] == v] + [
            scale(row, -1 if a == v else 1)
            for (a, b), row in zip(graph.edges, y)
            if v in (a, b)
        ]

    traces = [trace(arguments(p, y, v)) for v in (0, 1)]
    assert prod(traces)

    # Check the weights also under a nonsingular non-unimodular change.
    def transform(r):
        return [2 * r[1] - r[0], r[1], r[2] + r[3], 3 * r[3], r[4] + r[0]]

    pp = [transform(r) for r in p]
    ph, yy = integer_flows(pp)
    assert ph == [transform(r) for r in phi]
    assert coefficient(yy) == scale(co, (-3) ** h)
    assert [trace(arguments(pp, yy, v)) for v in (0, 1)] == scale(traces, (-3) ** 4)
    # Remove one slot and send its momentum to a different vertex.
    # The transfer denominator is independent of sources. Clear it if needed.
    soft = [0, 0]
    for s, v in enumerate(labels):
        k = next(i for i, l in enumerate(labels) if l != v)
        shifted = [r[:] for r in p]
        shifted[k] = transfer(shifted[k], p[s], 1)
        shifted[s] = [0] * 5
        _, u = solve(shifted)
        L = lcm(*(z.denominator for r in u for z in r))
        u = [[int(z * L) for z in r] for r in u]
        if v >= 2:
            assert not any(coefficient(u))
            soft[1] += 1
        else:
            a = arguments([scale(r, L) for r in shifted], u, v)
            i = a.index([0] * 5)
            j = (i + 1) % 7
            assert not trace(a)
            # Each determinant is affine on an opposite two-slot transfer.
            # Its fourth power has derivative determined by +/-1 and +/-2.
            for axis in dimension:
                vals = {}
                for q in [-2, -1, 1, 2]:
                    b = [r[:] for r in a]
                    b[i][axis] += q
                    b[j][axis] -= q
                    vals[q] = trace(b)
                assert vals[2] - vals[-2] == 8 * (vals[1] - vals[-1])
                soft[0] += 1
    # A transverse row difference dual to a motion on two nonparallel slots.
    # Choose a nonzero three-by-three minor if this graph has one.
    first = 0
    for i, j in combinations(range(len(labels)), 2):
        if labels[i] == labels[j]:
            continue
        d = transfer(phi[labels[i]], phi[labels[j]], -1)
        for slots in combinations(dimension, 3):
            value = det([[r[l] for l in slots] for r in (p[i], p[j], d)])
            if value:
                first = Q(value) * prod(traces) * co[0] ** 2
                break
        if first:
            break
    assert first
    return dict(
        genus=g,
        loops=h,
        external=len(labels),
        minors=len(full),
        soft=soft,
        signed_test=str(first),
        cofactor=str(co[0]),
        digest=sha256(str(full).encode()).hexdigest(),
    )


if __name__ == "__main__":
    graphs = [
        Graph(2, [(0, 1)]),
        polygon(6),
        theta(3, 4, 4)[0],
        subdivide(4, list(combinations(range(4), 2)), [3, 3, 3, 3, 2, 2]),
        subdivide(6, list(product(range(3), range(3, 6))), [3, 2, 2, 2, 3, 2, 2, 2, 3]),
    ]
    print(json.dumps([check(graph) for graph in graphs], indent=2))
