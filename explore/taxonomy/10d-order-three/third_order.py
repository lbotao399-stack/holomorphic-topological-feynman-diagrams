"""Ordered third-order terms of bare holomorphic Chern--Simons theory on C^5."""

import ast
import json
import re
import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
from random import Random

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ASSEMBLY = ROOT / "explore/circuit-general/assembly"
sys.path[:0] = [str(ROOT / "code"), str(ASSEMBLY), str(HERE.parent / "qn-holomorphic")]
from htk import brute, kernel_exact
from htk.bulk_kernels import _scalar_components
from htk.graph import from_networkx
from htk.catalog import is_sp
from htk.forest_periods import _research_module
from htk.topological_polynomial import BulkPolynomial, source_vectors
from periods import period
from sets import instance, items
from wick import GraphAlg


class ThreeLoopPolynomial(BulkPolynomial):
    """Use the eight-row linear determinant from the original tetrahedron calculation."""

    def determinant(self, matrix):
        size = len(matrix)
        if self.graph.loops == 3 and size == 8 and not self.symbolic_sources:
            # A k-row minor has degree at most k in the edge times. Check
            # worst-case polynomial and row sizes before the subset expansion.
            terms = [comb(self.graph.ne + k, k) for k in range(size + 1)]
            if (
                terms[-1] <= self.max_terms
                and max(comb(size, k) * n for k, n in enumerate(terms)) <= self.max_total_terms
                and all(p.total_degree() <= 1 for row in matrix for p in row)
            ):
                module = _research_module(
                    "explore/nonSP/verify/k4_periods/current_minor.py", "_htk_bulk_current_minor"
                )
                return module.polynomial_det(matrix, self.context)
        return super().determinant(matrix)


def integrate(density, word=()):
    """Integrate any finite word of original (edge, coordinate) currents."""
    core, coefficients, power, _ = _scalar_components(density, word)
    assert power.denominator == 1
    result = Counter()
    for powers, coefficient in coefficients.items():
        for label, value in period(core, powers, int(power)).items():
            assert label in ("1", "z3")
            result[label] += coefficient * value
    return tuple(Fraction(result[label]) for label in ("1", "z3"))


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])


def reroot(original, root, sources):
    """Move the root last, orient every edge upwards, and transport the momenta."""
    graph, lab = from_networkx(nx.Graph(original.edges), root=root)
    positions = {edge: i for i, edge in enumerate(graph.edges)}
    old_edges, flips = [None] * graph.ne, [None] * graph.ne
    for i, (u, v) in enumerate(original.edges):
        left, right = lab[u], lab[v]
        j = positions[tuple(sorted((left, right)))]
        old_edges[j], flips[j] = i, 1 if left < right else -1
    sign = permutation_sign([lab[v] for v in range(graph.nv)]) * (-1) ** flips.count(-1)
    moved = [sources[v] for v in sorted(lab, key=lab.get)]
    return graph, old_edges, flips, sign, moved


def wick(ga, input_count, binding):
    """Koszul sign for an injective binding into an ordered word of odd ghosts."""
    if len(binding) != len(ga.spokes) or len(set(binding)) != len(binding):
        raise ValueError("Each spoke needs a distinct input letter.")
    if any(i < 0 or i >= input_count for i in binding):
        raise ValueError("Input position outside the original word.")
    ends = {(e, v): 1 for e, edge in enumerate(ga.edges) for v in edge if v != ga.root}
    return ga.sign(ends, dict.fromkeys(ga.outputs, 1), [1] * input_count, binding)


def ordered_colour(ga, vertex, inverse, inputs, outputs):
    """Contract f(X,Y,Z)=<X,[Y,Z]> with input covectors and output color vectors."""
    if len(inputs) != len(ga.spokes) or len(outputs) != len(ga.outputs):
        raise ValueError("The colors must cover all ordered spokes and outputs.")
    vertex, inverse = np.asarray(vertex, dtype=object), np.asarray(inverse, dtype=object)
    operands = []
    for v in range(ga.nb):
        operands.extend((vertex, list(range(3 * v, 3 * v + 3))))
    for e, (u, v) in enumerate(ga.edges):
        if v == ga.root:
            vec = inverse @ np.asarray(inputs[ga.spokes.index(e)], dtype=object)
            operands.extend((vec, [ga.pos[e, u]]))
        else:
            operands.extend((inverse, [ga.pos[e, u], ga.pos[e, v]]))
    for (v, j), vec in zip(ga.outputs, outputs, strict=True):
        operands.extend((np.asarray(vec, dtype=object), [ga.pos["out", v, j]]))
    return np.asarray(np.einsum(*operands, [], optimize="greedy")).item()


def ordered_term(graph, sources, jets, vertex, inverse, inputs, outputs, binding, stabilizer):
    """One Wick assignment. Input colors and jet words are in observable order."""
    if (graph.nv, graph.ne) != (14, 16) or stabilizer < 1:
        raise ValueError("Expected a rooted three-loop C^5 graph and its symmetry divisor.")
    ga = GraphAlg(graph.root, graph.edges)
    if len(jets) != len(inputs):
        raise ValueError("Every input needs a (possibly empty) word of coordinates.")
    sign = wick(ga, len(inputs), binding)
    word = tuple((e, i) for e, k in zip(ga.spokes, binding, strict=True) for i in jets[k])
    colour = ordered_colour(ga, vertex, inverse, [inputs[k] for k in binding], outputs)
    # Sources occur on surviving fields and the insertion.
    sources = source_vectors(graph, sources, H=5)
    if any(any(sources[v]) for v in range(ga.nb) if ga.nout[v] == 0):
        raise ValueError("A bulk vertex without an output must have zero source.")
    if any(not 0 <= i < 5 for _, i in word):
        raise ValueError("Holomorphic coordinates are numbered zero through four.")
    if word and is_sp(nx.Graph(graph.edges)):
        moment = (kernel_exact(graph, sources, powers=dict(Counter(word)), check=1), 0)
    else:
        moment = integrate(ThreeLoopPolynomial(graph, sources, H=5, T=0, check=False), word)
    return tuple(-Fraction(sign * colour, stabilizer) * c for c in moment)


def atlas_values():
    rows = {}
    pattern = re.compile(r"^bulk3_5 #(\d+) core=\w+ bare=(\{[^}]*\})")
    for line in (ASSEMBLY / "results_bulk3_5_o2.log").read_text().splitlines():
        match = pattern.match(line)
        if match:
            rows["bulk3_5", int(match[1])] = ast.literal_eval(match[2])
    for line in (ASSEMBLY / "results" / "cone5_o2.jsonl").read_text().splitlines():
        row = json.loads(line)
        rows["cone5", row["idx"]] = row["bare"]
    assert len(rows) == 83 + 28
    return rows


def cubic_colours():
    vertex = np.zeros((3, 3, 3), dtype=object)
    for i in range(3):
        vertex[i, (i + 1) % 3, (i + 2) % 3] = 1
        vertex[i, (i + 2) % 3, (i + 1) % 3] = -1
    return vertex, np.eye(3, dtype=int).astype(object)


def certificate():
    reference = atlas_values()
    vertex, metric = cubic_colours()
    counts, mass = Counter(), Counter()
    for family in ("cone5", "bulk3_5"):
        for idx, (shape, base_root, supported) in items(family):
            original, _, _, sources = instance(family, idx, shape, base_root, supported, 5)
            density = ThreeLoopPolynomial(original, sources, H=5, T=0, check=False)
            times = [i + 1 for i in range(original.ne)]
            density.check_at(times)
            original_density = brute.density(original, times, sources).rational()
            bare = integrate(density)
            assert bare == tuple(Fraction(reference[family, idx].get(k, 0)) for k in ("1", "z3"))
            assert any(bare)
            nx_graph = nx.Graph(original.edges)
            autos = list(nx.isomorphism.GraphMatcher(nx_graph, nx_graph).isomorphisms_iter())
            seen, roots = set(), []
            eligible = [
                r
                for r in sorted(nx_graph)
                if all(nx_graph.degree(v) <= 3 for v in nx_graph if v != r)
            ]
            for root in eligible:
                if root in seen:
                    continue
                orbit = {mapping[root] for mapping in autos}
                seen.update(orbit)
                stabilizer = sum(mapping[root] == root for mapping in autos)
                assert stabilizer * len(orbit) == len(autos)
                graph, edges, flips, sign, moved = reroot(original, root, sources)
                ga = GraphAlg(graph.root, graph.edges)
                internal = nx_graph.copy()
                internal.remove_node(root)
                assert nx.is_connected(internal)
                cycles = internal.number_of_edges() - internal.number_of_nodes() + 1
                assert cycles == 4 - len(ga.spokes) and len(ga.outputs) == 7 + len(ga.spokes)
                assert not any(any(moved[v]) for v in range(ga.nb) if ga.nout[v] == 0)
                native = brute.density(graph, [times[e] for e in edges], moved).rational()
                assert native == sign * original_density
                counts[cycles] += 1
                mass[cycles] += Fraction(1, stabilizer)
                binding = list(range(len(ga.spokes)))
                wick_sign = wick(ga, len(binding), binding)
                # Compare the direct Wick rule with the single deletion permutation.
                initial = list(range(ga.nbulk + len(binding)))
                removed = []
                for e in reversed(range(graph.ne)):
                    u, v = graph.edges[e]
                    removed.extend(
                        (
                            ga.nbulk + ga.spokes.index(e) if v == ga.root else ga.pos[e, v],
                            ga.pos[e, u],
                        )
                    )
                assert wick_sign == permutation_sign(
                    removed + [i for i in initial if i not in removed]
                )
                for attempt in range(32):
                    seed = 12000 + 100 * idx + root + 10000 * attempt
                    rng = Random(seed)
                    vectors = [
                        [rng.randrange(-5, 6) for _ in range(3)]
                        for _ in range(len(binding) + len(ga.outputs))
                    ]
                    colour = int(
                        ordered_colour(
                            ga, vertex, metric, vectors[: len(binding)], vectors[len(binding) :]
                        )
                    )
                    if colour:
                        break
                else:
                    raise ValueError(f"No nonzero ordered color at {family} {idx}, root {root}.")
                factor = -Fraction(sign * wick_sign * colour, stabilizer)
                roots.append(
                    dict(
                        root=root,
                        cycles=cycles,
                        stabilizer=stabilizer,
                        orientation=sign,
                        wick=wick_sign,
                        colour_seed=seed,
                        colour=colour,
                        ordered_value=[str(factor * x) for x in bare],
                    )
                )
            assert seen == set(eligible)
            yield dict(
                family=family,
                index=idx,
                edges=original.edges,
                sources=sources,
                bare=list(map(str, bare)),
                roots=roots,
            )
    assert counts == {0: 28, 1: 249, 2: 594}
    assert mass == {0: Fraction(155, 8), 1: Fraction(869, 4), 2: Fraction(4345, 8)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(certificate())
    encoded = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows)
    path = HERE / "rooted.jsonl"
    if args.write:
        path.write_text(encoded)
    elif path.read_text() != encoded:
        raise ValueError("The ordered graph certificate differs from the replay.")
    print(
        len(rows), "integrated kernels,", sum(len(row["roots"]) for row in rows), "rooted operators"
    )
