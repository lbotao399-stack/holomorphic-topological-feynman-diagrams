"""Integrate both orientations of a triangle region and join common five-loop graphs."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import prod
from pathlib import Path

from flint import fmpz_mat
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

import shift
import soft
from soft import bracket, mom, parity

HERE = Path(__file__).resolve().parent
SCALE = 108


def combine(row):
    a, _, c, d, e, f, g = row
    return [108 * c - 94 * a + 12 * d + 960 * f, 108 * e - 7 * a - 6 * d + 60 * f, 108 * g]


def finite():
    original = json.loads((HERE / "shift.json").read_bytes())
    difference = [
        [F(x) - y for x, y in zip(v, w)]
        for v, w in zip(original["known_derivatives"], shift.lower())
    ]
    terms = list(zip(*[[x / (6 * SCALE) for x in combine(row)] for row in zip(*difference)]))
    return dict(
        finite=[[str(x) for x in row] for row in terms],
        floors_10_14=shift.signs([row + (0, 0) for row in terms]),
    )


def incidence(edges, n):
    return [[int(u == i) - int(v == i) for u, v in edges] for i in range(n - 1)]


def frame(edges):
    """A basis on a quotient in canonical order. Any orientation works."""
    tree = nx.Graph()
    tree.add_nodes_from(range(11))
    rows = []
    for i, (a, b) in enumerate(edges):
        if nx.has_path(tree, a, b):
            path = nx.shortest_path(tree, b, a)
            row = [0] * 15
            row[i] = 1
            for u, v in zip(path, path[1:]):
                j = tree[u][v]["index"]
                row[j] = 1 if u < v else -1
            rows.append(row)
        else:
            tree.add_edge(a, b, index=i)
    assert len(rows) == 5
    return rows


def signature(graph):
    # A fast invariant only. Use full isomorphisms inside each class.
    return tuple(sorted(tuple(sorted(d.values())) for _, d in nx.all_pairs_shortest_path_length(graph)))


def identify(cache, j, graph):
    assert graph.number_of_edges() == 15 and len(graph) == 11
    nodes = sorted(graph)
    bucket = cache[signature(graph)]
    for record in bucket:
        maps = GraphMatcher(graph, nx.Graph(record["edges"])).isomorphisms_iter()
        order = min((tuple(w[i] for i in nodes) for w in maps), default=None)
        if order:
            return record, dict(zip(nodes, order))
    mapping = {u: i for i, u in enumerate(nodes)}
    edges = sorted(tuple(sorted((mapping[u], mapping[v]))) for u, v in graph.edges)
    slots = sorted(mapping[u] for u in nodes if graph.degree(u) == 2)
    assert len(slots) == 3
    record = dict(id=j, edges=edges, slots=slots, cycles=frame(edges), terms=[])
    bucket.append(record)
    return record, mapping


def quotient(edges, size, vertices):
    """Triangle order, oriented three edges, vertices identified, five-loop edges."""
    if size == 1:
        a, b, c = vertices
        triangle = [(b, c), (c, a), (a, b)]
        fold = {i: c if i in vertices else i for i in range(13)}
    else:
        assert size == 5
        x, y = sorted(set(range(13)) - set(vertices))
        assert x >= 10 and y >= 10
        g = nx.Graph(edges)
        (u,) = set(g[y]) - {x}
        (v,) = set(g[x]) - {y}
        assert u != v
        triangle = [(y, u), (v, x), (x, y)]
        fold = {i: i for i in vertices}
    local = [edges.index(e) if e in edges else edges.index(e[::-1]) for e in triangle]
    outer = {i: (fold[a], fold[b]) for i, (a, b) in enumerate(edges) if i not in local}
    return triangle, local, fold, outer


def insert(cache, j, edges, size, vertices, denominator, velocity):
    triangle, local, fold, outer = quotient(edges, size, vertices)
    record, mapping = identify(cache, j, nx.Graph(list(outer.values())))
    cycle, slots = record["cycles"], record["slots"]
    # Map each original edge to a signed index in triangle + canonical quotient.
    order = list(local) + [None] * 15
    orientation = [1 if edges[i] == e else -1 for e, i in zip(triangle, local)] + [0] * 15
    for i, (x, y) in outer.items():
        a, b = mapping[x], mapping[y]
        k = 3 + record["edges"].index(tuple(sorted((a, b))))
        order[k] = i
        orientation[k] = 1 if a < b else -1
    assert sorted(order) == list(range(18))
    ring = [1, 1, 1] + [0] * 15
    if size == 1:
        # Crossing indices signed outward from each triangle vertex.
        flags = []
        for v in vertices:
            if v >= 10:
                flags.append(0)
            else:
                (i,) = [e for e in outer if v in edges[e]]
                k = order.index(i)
                flags.append((k - 2) * orientation[k] * (1 if edges[i][0] == v else -1))
        def outgoing(row, index):
            return 0 if not index else (1 if index > 0 else -1) * row[abs(index) - 1]

        rows = [ring] + [
            [-outgoing(r, flags[1]), outgoing(r, flags[0]), 0] + r for r in cycle
        ]
        labels = [mapping[fold[i]] for i in range(10, 13)]
        p, q = [mom[labels.index(i)] for i in slots[:2]]

        def transport(w, h):
            i = local[h]
            v = w[2 * i : 2 * i + 2]
            s = orientation[h] * bracket(p, q)
            return [s * bracket(v, q), s * bracket(p, v)]

        terms = [[transport(w, h) for h in range(3)] for w in velocity]
        if not flags[2]:
            z = mom[slots.index(mapping[vertices[2]])]
            assert all(bracket(r[0], z) == bracket(r[1], z) for r in terms)
        data = dict(flags=flags, vectors=terms)
        slot_sign = 1
    else:
        (y, u), (v, x), _ = triangle
        (z,) = [i for i in vertices if i >= 10]
        graph = nx.Graph()
        graph.add_edges_from(record["edges"])
        # The lift requires incoming current +1 at u from the ring and -1 at v.
        path = nx.shortest_path(graph, mapping[u], mapping[v])
        for a, b in zip(path, path[1:]):
            k = record["edges"].index(tuple(sorted((a, b))))
            ring[k + 3] = 1 if a < b else -1
        rows = [ring] + [[0] * 3 + r for r in cycle]
        slot_sign = parity([x, y, z]) * parity([mapping[i] for i in (u, v, z)])

        def weight(w, k):
            i = order[k]
            return orientation[k] * bracket(w[2 * i : 2 * i + 2], mom[z - 10])

        data = dict(
            pair=sorted((mapping[u], mapping[v])),
            weights=[[weight(w, k) for k in range(3, 18)] for w in velocity],
        )
    # Bring cycles back to original edge directions and order. Test all incidences.
    basis = []
    for r in rows:
        row = [0] * 18
        for i, sg, val in zip(order, orientation, r):
            row[i] = sg * val
        basis.append(row)
    B = incidence(edges, 13)
    assert fmpz_mat(B) * fmpz_mat(basis).transpose() == fmpz_mat(12, 6)
    det = int(fmpz_mat(B + basis).det())
    assert abs(det) == int((fmpz_mat(B) * fmpz_mat(B).transpose()).det())
    coefficient = -parity(order) * (1 if det > 0 else -1) * slot_sign
    record["terms"].append(dict(j=j, signed_denominator=coefficient * denominator, **data))
    return record["id"]


def stages(matrices, operation):
    hist = Counter()
    support = [0] * 3
    for M in matrices.values():
        x = [operation(r) for r in M]
        hist[fmpz_mat(x).rank()] += 1
        for i, col in enumerate(zip(*x)):
            support[i] += int(any(col))
    return dict(
        histogram=dict(sorted(hist.items())),
        total=sum(i * n for i, n in hist.items()),
        support=support,
    )


def optimum(matrices, grouped):
    (s, t), forced, sextic = shift.defects(matrices)
    goal = 47 if grouped else 258
    if grouped:
        assert not shift.search(t, 5)
        bound = 4
    else:
        one = Counter({r: n for r, n in t.items() if r and len(r) == 1})
        many = Counter({r: n for r, n in t.items() if r and len(r) >= 2})
        assert not shift.search(one, 5) and not shift.search(many, 15)
        bound = 4 + 14 + t[()]
    flats = shift.search(s, goal - bound)
    survivors = {}
    for flat, n in flats.items():
        rest = shift.restrict(t, flat)
        if grouped:
            assert not shift.search(rest, goal + 1 - n, flat)
        if shift.search(rest, goal - n, flat):
            survivors[flat] = n
    if not grouped:
        ((plane, n),) = survivors.items()
        eq = shift.fixed(plane)
        ((pt, m),) = shift.search(shift.restrict(t, eq), goal - n, eq).items()
        assert n + m == goal and len(pt) == 9
        assert [-F(row[-1], row[i]) for i, row in enumerate(pt[:6])] == [
            -1, 1, -F(25, 7), -F(7, 120), -F(1, 10), -F(13, 140)
        ]
    return dict(
        forced=forced, sextic=sextic, automatic=[s[()], t[()]], second_bound=bound,
        first_threshold=goal - bound, intersections=len(flats),
        surviving=sorted(survivors.values()), saving=goal,
    )


def separate(v):
    a, _, c, d, e, f, g = v
    return [840 * (c - a + d) - 3000 * f, 840 * e - 49 * a - 84 * d - 78 * f, 840 * g]


def run(path):
    support, raw, points, _ = shift.residual(shift.polynomial_tables())
    cores = {
        gr["core"]: tuple((r[0], r[-1]) for r in gr["chains"])
        for gr in soft.load("graphs_10")
    }
    cache = defaultdict(list)
    grouped, six, plain = defaultdict(list), {}, []
    kinds = Counter()
    marked = {}
    for (j, g, m, old, _), line in zip(raw, points, strict=True):
        tag, *terms = map(int, line.split())
        assert tag == j and len(terms) == (6 + 2 + 14) * 18
        rows = [terms[k : k + 36] for k in range(144, len(terms), 36)]
        assert len(rows) == 7
        W = list(zip(*(combine(v) for v in zip(*rows))))
        D = (old // shift.SCALE) * SCALE
        _, edges = soft.census.expanded_graph(cores[g], [1 + i for i in m], 10)
        cut = list(soft.critical(edges))
        n, mask, source = cut[0] if cut else (0, 0, 0)
        kinds[n, source] += 1
        if n in (1, 5):
            vertices = [i for i in range(13) if mask >> i & 1]
            k = insert(cache, j, edges, n, vertices, D, W)
            if n == source == 1:
                c, a, b = support[j]
                assert a == b
                marked[j] = support[j]
                support[j] = [[x - 3 * y for x, y in zip(c, a)]]
            grouped[k].extend(support[j])
        else:
            six[j] = support[j]
            if any(any(combine(v)) for v in support[j]):
                plain.append([j, g, m, D, W])
    assert len(marked) == 149 and len(grouped) == 62 and len(six) == 599
    before = stages(marked, shift.shifted)
    assert before["histogram"] == {1: 49, 2: 100}
    post = stages(support, separate)
    assert post["total"] == 2366
    five = sorted((r for group in cache.values() for r in group), key=lambda r: r["id"])
    costs = [stages(M, combine) for M in (grouped, six)]
    assert [row["total"] for row in costs] == [125, 1167]
    stream = "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in plain + five)
    if path:
        Path(path).write_text(stream)
    beta = F(2, 3) * F(24 * 32, prod(range(5, 14, 2)))
    assert beta == F(512, 45045)
    return dict(
        sectors={f"{r},{s}": v for (r, s), v in sorted(kinds.items())},
        marked_before=before, ungrouped=post, ungrouped_proof=optimum(support, False),
        sizes=dict(sorted(Counter(len(r["terms"]) for r in five).items())),
        five_loop=costs[0], six_loop=costs[1],
        grouped_proof=optimum(dict(grouped) | six, True),
        omitted=sorted(set(six) - {row[0] for row in plain}), outer_factor=str(beta),
        **finite(), outputs_sha256=sha256(stream.encode()).hexdigest(),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--rows")
    print(json.dumps(run(parser.parse_args().rows), indent=2))
