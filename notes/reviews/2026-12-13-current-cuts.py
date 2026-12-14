"""Exact factorization and side tensor ranks at the clean two-edge cuts."""

from itertools import combinations
from collections import defaultdict, Counter
from math import prod, gcd
from types import SimpleNamespace


import json, sys
import networkx as nx
from flint import (
    fmpq_mat as MatrixQ,
    fmpq_mpoly_ctx,
    fmpz_mpoly_ctx,
    fmpz_mat as Matrix,
    fmpq as Q,
)
import verify_20261213_bulk3_angular as base

sys.path.insert(0, str(base.CG / "five-loop-completion"))
from bulk3_periods import Graph, tree_flow, current_minor

check = base.check


def enumerate_cuts():
    for row in base.DATA:
        graph = nx.Graph(row["edges"])
        for e, f in combinations([tuple(a) for a in row["edges"] if max(a) < 8], 2):
            g = graph.copy()
            g.remove_edges_from((e, f))
            if nx.is_connected(g):
                continue
            pieces = []
            for nodes in nx.connected_components(g):
                marks = sorted(nodes.intersection(row["S0"]))
                (first,) = nodes.intersection(e)
                (last,) = nodes.intersection(f)
                check(len(marks) == 2 and first != last, "Boundary counts")
                pieces.append((g.subgraph(nodes), tuple([*marks, first, last])))
            check(len(pieces) == 2, "Non-simple cut")
            yield row["index"], e, f, pieces


def chains(g, labels):
    pins = labels[:2]
    segments = []
    for i in sorted(set(g) - set(pins)):
        for v in sorted(g[i]):
            path = [i, v]
            while path[-1] in pins:
                (j,) = set(g[path[-1]]) - {path[-2]}
                path.append(j)
            if path[-1] > i:
                segments.append(path)
    return segments


def solve(g, labels, other):
    paths = chains(g, labels)
    r = len(paths)
    h = g.number_of_edges() - len(g) + 1
    C = fmpz_mpoly_ctx.get(tuple(f"R{i}" for i in range(r + 2)))
    vars = C.gens()
    lengths = {}
    for j, path in enumerate(paths):
        stops = [0] + [vars[r + labels.index(v)] for v in path[1:-1]] + [1]
        for a, b, u, v in zip(path, path[1:], stops, stops[1:]):
            lengths[tuple(sorted((a, b)))] = vars[j] * (v - u)
    vertices = sorted(g)
    positions = [vertices.index(u) for u in labels]
    edges = [tuple(vertices.index(v) for v in e) for e in sorted(lengths)]
    check(
        len(edges) == g.number_of_edges() == 3 * h + 1 and h + other == 4, "Dimension"
    )
    graph = Graph(len(g), edges)
    sources = [
        [int(i == s) - int(i == positions[-1]) for s in positions[:3]]
        for i in range(len(g))
    ]
    tree = tuple(graph.spanning_tree())
    flow = tree_flow(graph, sources, tree)
    terms = [lengths[e] for e in sorted(lengths)]
    simple = SimpleNamespace(n=h, N=len(edges), C=graph.cycle_matrix(tree))
    bare = current_minor.numerator(
        simple, sources, [[int(v) for v in row] for row in flow], edge_times=terms
    )
    phi = C.constant(0)
    # Average the dipole current over all trees, testing its voltage
    # on one fixed path independent of the tree being averaged.
    fixed = nx.shortest_path(nx.Graph(edges), *positions[:2])
    for k in combinations(range(len(edges)), len(vertices) - 1):
        G = nx.Graph(edges[i] for i in k)
        if len(G) != len(vertices) or not nx.is_tree(G):
            continue
        q = prod(t for i, t in enumerate(terms) if i not in k)
        p = nx.shortest_path(G, *positions[2:])
        F = {e for e in zip(p, p[1:])}
        for a, b in zip(fixed, fixed[1:]):
            sign = int((a, b) in F) - int((b, a) in F)
            if sign:
                phi += q * sign * terms[edges.index(tuple(sorted((a, b))))]
    value = bare * phi ** (other + 1)
    grouped = defaultdict(lambda: [0] * 25)
    for powers, w in value.terms():
        p = tuple(map(int, powers))
        i, j = p[-2:]
        check(max(i, j) <= 4, "Degree")
        grouped[p[:-2]][5 * i + j] = int(w)
    basis = set()
    for row in grouped.values():
        d = gcd(*row)
        if next(u for u in row if u) < 0:
            d = -d
        basis.add(tuple(x // d for x in row))
    dim = Matrix(sorted(basis)).rank()
    return (
        dict(
            h=h,
            other=other,
            dimension=dim,
            terms=len(value),
            bare=len(bare),
            transfer=len(phi),
            lengths=len(grouped),
            patterns=len(basis),
        ),
        value,
        paths,
    )


def sample(index):
    """The full directed log-volume computation, using no side information."""
    solve = base.original(index)
    edges = list(map(tuple, base.DATA[index]["edges"]))
    incidence = base.incidence(edges, list(range(12)))
    for j in range(3):
        w = [
            1 + (k + j + 1) ** 2 + (k + 1) * (k + 3 * j + 1) ** (j + 1)
            for k in range(16)
        ]
        times = list(map(Q, w))
        scaled = MatrixQ([[x / r for x in row] for r, row in zip(times, incidence)])
        U = (MatrixQ(incidence).transpose() * scaled).det() * prod(times)
        density = solve(times)[0]
        yield dict(zip(edges, w)), density * U**8 / prod(w)


def side_value(poly, paths, labels, w):
    times = []
    shares = [None] * 2
    for p in paths:
        weights = [w[tuple(sorted(e))] for e in zip(p, p[1:])]
        times.append(sum(weights))
        for k, v in enumerate(p[1:-1], 1):
            shares[labels.index(v)] = Q(sum(weights[:k]), times[-1])
    return poly(*(times + shares))


def run():
    facts = []
    ranks = {}
    histogram = Counter()
    tests = {}
    for i, e, f, sides in enumerate_cuts():
        if i not in tests:
            tests[i] = list(sample(i))
        info = []
        values = [Q(1)] * len(tests[i])
        for g, labels in sides:
            h = g.number_of_edges() - len(g) + 1
            item, poly, paths = solve(g, labels, 4 - h)
            ctx = fmpq_mpoly_ctx.get(tuple(f"r{j}" for j in range(len(paths) + 2)))
            pp = ctx.from_dict(poly.to_dict())
            for j, (w, v) in enumerate(tests[i]):
                values[j] *= side_value(pp, paths, labels, w)
            info.append(item)
        signs = [v / u for u, (_, v) in zip(values, tests[i]) if u]
        check(
            len(signs) == len(tests[i]) and len(set(signs)) == 1 and abs(signs[0]) == 1,
            ("Signed product", i, e, f, signs),
        )
        dim = prod(s["dimension"] for s in info)
        check(ranks.setdefault(i, dim) == dim, "Other cut")
        signature = tuple(sorted(z["h"] for z in info))
        histogram[str(signature)] += 1
        facts.append(
            dict(index=i, cut=[e, f], sides=info, rank=dim, sign=int(signs[0]))
        )
    check(sorted(ranks) == list(range(69)), "Clean cuts")
    return dict(
        cuts=len(facts),
        comparisons=3 * len(facts),
        graphs=len(ranks),
        histogram=histogram,
        total=sum(ranks.values()),
        ranks=[ranks[i] for i in range(69)],
        multiplicities=Counter(ranks.values()),
        details_sha256=base.digest(facts),
        signs=[z["sign"] for z in facts],
    )


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=1))
