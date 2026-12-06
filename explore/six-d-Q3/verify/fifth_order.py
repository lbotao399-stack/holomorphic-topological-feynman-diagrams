"""Compare every marked Gaussian and every source-to-spoke coefficient through order five."""

import json
import sys
from argparse import ArgumentParser
from fractions import Fraction
from math import comb
from pathlib import Path
from random import Random

import networkx as nx

from marked_volume import marked, parity

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "code"))
from htk import Graph, SPReduction, brute
from rooted_trees import graphs
from wick_weights import automorphisms, wick_sign


def wick_weight(graph):
    """Sign of the whole contraction permutation and the root stabilizer."""
    word = []
    for v in range(graph.root):
        word.extend((e, v) for e, (_, head) in enumerate(graph.edges) if head == v)
        word.extend(("output", v, j) for j in range(3 - graph.degree(v)))
        word.extend((e, v) for e, (tail, _) in enumerate(graph.edges) if tail == v)
    word.extend((e, graph.root) for e, (_, head) in enumerate(graph.edges) if head == graph.root)
    deleted = [word.index((e, v)) for e, edge in enumerate(graph.edges) for v in edge]
    surviving = sorted(set(range(len(word))) - set(deleted))
    sign = parity(deleted + surviving) * (-1) ** comb(graph.degree(graph.root), 2)
    graph_nx = nx.Graph(graph.edges)
    isomorphisms = nx.isomorphism.GraphMatcher(graph_nx, graph_nx).isomorphisms_iter()
    stabilizer = sum(f[graph.root] == graph.root for f in isomorphisms)
    assert sign == wick_sign(graph.edges, graph.root)
    assert stabilizer == automorphisms(graph.edges, graph.root)
    return Fraction(sign, stabilizer)


def controls():
    rng = Random(305110)
    historical = [json.loads(row) for row in (HERE.parent / "five_loop_periods.jsonl").read_text().splitlines()]
    table = {}
    for order in range(1, 6):
        rows = []
        for number, edges in enumerate(graphs(order), 1):
            graph = Graph(2 * order + 2, edges)
            outputs = [v for v in range(graph.root) if graph.degree(v) == 2]
            spokes = [i for i, (_, head) in enumerate(edges) if head == graph.root]
            weight = wick_weight(graph)
            if order == 5:
                entry = historical[number - 1]
                assert entry["number"] == number and Fraction(entry["wick_weight"]) == weight
                lam = {int(v): p for v, p in entry["momenta"].items()}
            else:
                lam = {v: [rng.randrange(-7, 8) for _ in range(3)] for v in outputs}
            times = [rng.randrange(1, 18) for _ in edges]
            sources = [lam.get(v, [0, 0, 0]) for v in range(graph.root)]
            _, facets = marked(edges, graph.root, times, sources)
            density = facets[0] / times[0]
            assert density and all(f == density * t for f, t in zip(facets, times, strict=True))
            assert density == (-1) ** comb(order + 1, 2) * brute.density(graph, times, lam).rational()

            # Solve each independent source column at once. These columns apply to every
            # holomorphic coordinate separately and determine every finite input derivative.
            basis = {v: [int(v == w) for w in outputs] for v in outputs}
            red = SPReduction(graph)
            reduced = red.currents_at(basis, red.ratios_of_t(times))
            direct = brute.currents(graph, times, basis)
            assert all(reduced[e] == direct[e] for e in spokes)
            assert all(sum(direct[e][i] for e in spokes) == 1 for i in range(len(outputs)))
            rows.append(dict(graph=number, weight=str(weight), density=str(density),
                             heat_marks=len(edges), source_to_spoke=len(outputs) * len(spokes)))
        table[str(order)] = rows
    assert [len(rows) for rows in table.values()] == [1, 2, 5, 15, 49]
    return table


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = controls()
    path = HERE / "fifth_order.json"
    encoded = json.dumps(data, indent=2) + "\n"
    if args.write:
        path.write_text(encoded)
    else:
        assert path.read_text() == encoded
    for order, rows in data.items():
        print(order, len(rows), sum(r["heat_marks"] for r in rows),
              sum(r["source_to_spoke"] for r in rows))
