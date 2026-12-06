"""Check the scalar core directly from the graph left by deleting the insertion."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json

import networkx as nx

from tree_formula import TreeFormula
from wheel_terms import WheelReduction
from htk.catalog import tight_ok
from htk.graph import Graph


HERE = Path(__file__).resolve().parent


def attachment_core(graph, root):
    """Determine the wheel size from attachment sites, without scalar graph moves."""
    if graph.is_multigraph() or nx.number_of_selfloops(graph) or not nx.is_biconnected(graph):
        raise ValueError("Expected a simple biconnected graph.")
    complement = graph.copy()
    complement.remove_node(root)
    if not nx.is_connected(complement):
        raise ValueError("The complement of the insertion must be connected.")
    basis = nx.cycle_basis(complement)
    if not basis:
        return "SP"
    if len(basis) != 1:
        raise ValueError("The complement has more than one independent cycle.")
    rim = basis[0]
    complement.remove_edges_from(zip(rim, rim[1:] + rim[:1]))
    neighbors = set(graph[root])
    spokes = sum(not vertices.isdisjoint(neighbors)
                 for vertices in nx.connected_components(complement))
    if spokes < 2:
        raise ArithmeticError("An attachment is a cut vertex of the original graph.")
    return "SP" if spokes == 2 else ("K4" if spokes == 3 else f"W{spokes}")


def check_atlas():
    counts = Counter()
    for graph in nx.graph_atlas_g():
        if len(graph) < 3 or not nx.is_biconnected(graph):
            continue
        for root in graph:
            rank = graph.number_of_edges() - graph.degree(root) - len(graph) + 2
            if rank > 1:
                continue
            core = attachment_core(graph, root)
            if core != WheelReduction(graph.edges()).core:
                raise ArithmeticError("The marked complement disagrees with the scalar moves.")
            counts[core] += 1
    return dict(sorted(counts.items()))


def check_census():
    census = json.loads((HERE.parent / "fiveloop/enum_d3.json").read_text())["twistor"]
    counts = Counter()
    for row in census["tree"] + census["unicyclic"]:
        core = attachment_core(nx.Graph(row["edges"]), row["O"])
        if core != row["core"]:
            raise ArithmeticError("The marked cycle disagrees with the original census.")
        counts[core] += 1
    return dict(sorted(counts.items()))


def subdivided_wheel(spokes):
    # Subdivide every spoke once and one rim edge once. The apex remains the insertion.
    graph = nx.wheel_graph(spokes + 1)
    split = [(0, j) for j in range(1, spokes + 1)] + [(1, 2)]
    for vertex, (u, v) in enumerate(split, start=spokes + 1):
        graph.remove_edge(u, v)
        graph.add_edges_from(((u, vertex), (vertex, v)))
    return graph


def higher_loops():
    records = []
    for n in (6, 7):
        network = subdivided_wheel(n)
        if not tight_ok(network, 3):
            raise ArithmeticError("The original higher-loop graph is inadmissible.")
        edges = sorted(tuple(sorted(e)) for e in network.edges)
        graph = Graph(len(network), edges)
        if attachment_core(network, 0) != f"W{n}" or WheelReduction(edges).core != f"W{n}":
            raise ArithmeticError("Wrong higher-loop scalar wheel.")
        # All bivalent vertices and the insertion may carry sources. The last
        # bivalent vertex is grounded by Graph, so balance that row implicitly.
        sources = [[0, 0, 0] for _ in range(graph.nv - 1)]
        for v in range(graph.nv - 1):
            if v == 0 or network.degree(v) == 2:
                sources[v] = [((v+2)**(j+1) + (j+1)*v) % 17 - 8 for j in range(3)]
        formula = TreeFormula(graph, sources)
        times = [Fraction(j + 2, 1 + j % 3) for j in range(graph.ne)]
        density = formula.check_point(times)
        if not density:
            raise ArithmeticError("Higher-loop control has a degenerate density.")
        records.append({"loops": n, "edges": list(map(list, edges)), "sources": sources,
                        "times": list(map(str, times)), "trees": len(formula.flows),
                        "core": f"W{n}", "density": str(density)})
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = {"atlas_by_root": check_atlas(), "twistor_census": check_census(),
              "higher_loops": higher_loops()}
    path = HERE / "marked_core.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_text()):
        raise ArithmeticError("The marked-core certificate changed.")
    print(result["atlas_by_root"], result["twistor_census"],
          [(g["core"], g["trees"]) for g in result["higher_loops"]])
