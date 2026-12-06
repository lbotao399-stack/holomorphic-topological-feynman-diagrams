"""Heat-edge signs, independent color traces and original-spoke jets on C^5."""

import json
import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, prod
from random import Random

import networkx as nx

from third_order import (
    HERE,
    ROOT,
    ThreeLoopPolynomial,
    GraphAlg,
    _scalar_components,
    brute,
    cubic_colours,
    ordered_term,
    permutation_sign,
    reroot,
)
from htk import Graph, kernel_exact
from rgraphs import rooted_trees, rooted_unicyclic

sys.path.insert(0, str(ROOT / "explore/six-d-Q3/verify"))
from marked_volume import marked


def heat_marks(graph, sources):
    times = list(range(1, graph.ne + 1))
    raw, facets = marked(graph.edges, graph.root, times, sources[: graph.root])
    native = brute.density(graph, times, sources).rational()
    u = brute.symanzik_U(graph, times)
    # Coordinate-major rows of K vs cycle-major cotree rows (five coordinates).
    assert all(a == native * t * u**5 for a, t in zip(raw, times, strict=True))
    assert all(b == (-1) ** graph.loops * native * t for b, t in zip(facets, times, strict=True))
    return bool(native)


def split_colour(ga, inputs, outputs):
    """Cut each chord, sum its three basis colors, and bracket up the remaining tree."""
    tree = nx.Graph()
    tree.add_nodes_from(range(ga.nb))
    tree.add_edges_from(edge for edge in ga.edges if ga.root not in edge)
    branches = {frozenset(e) for e in nx.bfs_edges(tree, 0)}
    chords = [
        e
        for e, pair in enumerate(ga.edges)
        if ga.root not in pair and frozenset(pair) not in branches
    ]
    fixed = {("out", *pos): v for pos, v in zip(ga.outputs, outputs, strict=True)}
    fixed.update({("e", e): vec for e, vec in zip(ga.spokes, inputs, strict=True)})
    anchor = ("out", *ga.outputs[0])

    def grow(vertex, parent):
        legs = ga.legs[vertex]
        i = legs.index(parent)
        vectors = []
        for other in (legs[(i + 1) % 3], legs[(i + 2) % 3]):
            if other in fixed:
                vectors.append(fixed[other])
            else:
                u, v = ga.edges[other[1]]
                vectors.append(grow(u if v == vertex else v, other))
        a, b = vectors
        return tuple(
            a[(j + 1) % 3] * b[(j + 2) % 3] - a[(j + 2) % 3] * b[(j + 1) % 3] for j in range(3)
        )

    total = 0
    for choice in product(range(3), repeat=len(chords)):
        fixed.update(
            {
                ("e", e): tuple(int(j == i) for j in range(3))
                for e, i in zip(chords, choice, strict=True)
            }
        )
        total += sum(a * b for a, b in zip(fixed[anchor], grow(anchor[1], anchor), strict=True))
    return total


def tetrahedron_moment(original, sources, word):
    # The two-loop propagator cut is independent of the wheel-period recursion.
    sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
    from core import EDGES, checked_cut

    density = ThreeLoopPolynomial(original, sources, H=5, T=0, check=False)
    core, coefficients, power, _ = _scalar_components(density, word)
    order = [list(map(tuple, map(sorted, core))).index(e) for e in EDGES]
    answer = [Fraction(), Fraction()]
    for powers, c in coefficients.items():
        normal = Fraction(prod(factorial(p - 1) for p in powers), factorial(int(power) - 1))
        for i, x in enumerate(checked_cut(tuple(powers[j] for j in order))):
            answer[i] += c * normal * x
    return tuple(answer)


def jet_test(original, root, sources, stabilizer, non_sp=False):
    graph, edge_map, flips, sign, moved = reroot(original, root, sources)
    ga = GraphAlg(graph.root, graph.edges)
    rng = Random(2080 + root)
    binding = list(reversed([0, *range(2, len(ga.spokes) + 1)]))
    # Original slot 1 survives both of the contractions under comparison.
    inputs = [[rng.randrange(1, 9) for _ in range(3)] for _ in range(len(binding) + 1)]
    outputs = [[rng.randrange(-6, 7) for _ in range(3)] for _ in ga.outputs]
    jets = [() for _ in inputs]
    jets[binding[0]], jets[1] = (0,), (1, 4)
    if not non_sp:
        jets[binding[-1]] = (2,)
    word = [(e, i) for e, k in zip(ga.spokes, binding) for i in jets[k]]
    original_word = [(edge_map[e], i) for e, i in word]
    if non_sp:
        bare = tetrahedron_moment(original, sources, original_word)
    else:
        bare = (kernel_exact(original, sources, powers=dict(Counter(original_word)), check=1), 0)
    colour = split_colour(ga, [inputs[k] for k in binding], outputs)
    removed = []
    for e in reversed(range(graph.ne)):
        u, v = graph.edges[e]
        removed += [
            ga.nbulk + binding[ga.spokes.index(e)] if v == ga.root else ga.pos[e, v],
            ga.pos[e, u],
        ]
    koszul = permutation_sign(
        removed + [i for i in range(ga.nbulk + len(inputs)) if i not in removed]
    )
    factor = -Fraction(colour * koszul * sign * prod(flips[e] for e, _ in word), stabilizer)
    expected = tuple(factor * x for x in bare)
    actual = ordered_term(
        graph, moved, jets, *cubic_colours(), inputs, outputs, binding, stabilizer
    )
    assert actual == expected and any(actual)
    return dict(
        root=root, colour=colour, original_word=original_word, ordered_value=list(map(str, actual))
    )


def certificate():
    rows = [json.loads(line) for line in (HERE / "rooted.jsonl").read_text().splitlines()]
    marks, nonzero, colour_counts = Counter(), Counter(), Counter()
    rng = Random(535)
    for n in (1, 2):
        for g in rooted_trees(5, n) + rooted_unicyclic(5, n):
            graph = Graph(g["nb"] + 1, g["edges"])
            p = [
                [rng.randrange(-5, 6) for _ in range(5)] if graph.degree(v) == 2 else [0] * 5
                for v in range(graph.root)
            ]
            nonzero[n] += heat_marks(graph, p)
            marks[n] += graph.ne
    jets = []
    for row in rows:
        graph = Graph(14, row["edges"])
        nonzero[3] += heat_marks(graph, row["sources"])
        marks[3] += graph.ne
        for root in row["roots"]:
            moved, _, _, _, _ = reroot(graph, root["root"], row["sources"])
            ga = GraphAlg(moved.root, moved.edges)
            generator = Random(root["colour_seed"])
            vectors = [
                [generator.randrange(-5, 6) for _ in range(3)]
                for _ in range(len(ga.spokes) + len(ga.outputs))
            ]
            colour = split_colour(ga, vectors[: len(ga.spokes)], vectors[len(ga.spokes) :])
            assert colour == root["colour"] and colour
            colour_counts[root["cycles"]] += 1
        if row["index"] == 0 or (row["family"] == "bulk3_5" and row["index"] == 31):
            cycles = {r["cycles"]: r for r in row["roots"]}
            for kind, root in sorted(cycles.items()):
                control = jet_test(
                    graph,
                    root["root"],
                    row["sources"],
                    root["stabilizer"],
                    non_sp=row["index"] == 31,
                )
                jets.append(dict(family=row["family"], index=row["index"], cycles=kind, **control))
    assert marks == {1: 6, 2: 187, 3: 1776} and colour_counts == {0: 28, 1: 249, 2: 594}
    return dict(
        heat_marks=dict(marks),
        nonzero_heat_densities=dict(nonzero),
        independent_colours=dict(colour_counts),
        marked_operators=jets,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = certificate()
    path = HERE / "controls.json"
    encoded = json.dumps(data, indent=2) + "\n"
    if args.write:
        path.write_text(encoded)
    elif path.read_text() != encoded:
        raise ValueError("The independent controls differ from the recorded values.")
    print(
        data["heat_marks"], data["independent_colours"], len(data["marked_operators"]), "jet checks"
    )
