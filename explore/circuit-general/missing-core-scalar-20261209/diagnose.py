"""Replay exact exclusions of two shortcuts; do not infer any kernel value."""

from fractions import Fraction
from pathlib import Path
import json
import sys

from flint import fmpq_mat, fmpz_mat
import networkx as nx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "fiveloop/source_rank"),
               str(HERE.parent / "twistor-linear-height")]
from check import input_cases, density
from htk import brute
from htk.series import SeriesReduction
from htk.treeflow import tree_flow
from linear_height import linear_minor


def build():
    indices = {49, 51, 53, 54, 57, 58, 61, 65, 66, 67, 68}
    result = []
    for family, index, graph, sources in input_cases():
        if family != "D2" or index not in indices:
            continue
        cycles = fmpq_mat(graph.cycle_matrix())
        flow = fmpq_mat([[int(value) for value in row] for row in tree_flow(graph, sources)])
        network = nx.Graph(graph.edges)
        edge_index = {frozenset(edge): i for i, edge in enumerate(graph.edges)}
        permutations = [tuple(edge_index[frozenset((mapping[u], mapping[v]))] for u, v in graph.edges)
                        for mapping in nx.isomorphism.GraphMatcher(network, network).isomorphisms_iter()]
        times = list(range(1, graph.ne + 1))
        total = sum((density(graph, cycles, flow, [times[i] for i in permutation])
                     for permutation in permutations), 0)
        _, matrix, prefactor, source_scale = linear_minor(SeriesReduction(graph, sources))
        base = list(times)
        base[0] = 0
        constant = brute.symanzik_U(graph, base)
        base[0] = 1
        linear = brute.symanzik_U(graph, base) - constant
        point = [-int(constant)] + [int(linear) * value for value in base[1:]]
        if brute.symanzik_U(graph, point):
            raise ArithmeticError("The algebraic point is not on the Kirchhoff zero set.")
        numerator = Fraction(prefactor * int(fmpz_mat([[int(entry(*point)) for entry in row]
                                                     for row in matrix]).det()), source_scale)
        if not total or not numerator:
            raise ArithmeticError("The recorded shortcut exclusion no longer applies.")
        result.append({"index": index, "automorphisms": len(permutations),
                       "symmetrized_density_at_integer_times": str(total),
                       "kirchhoff_zero_times": point, "numerator_at_kirchhoff_zero": str(numerator)})
    return result


if __name__ == "__main__":
    expected = json.loads((HERE / "diagnostics.json").read_text())
    for row in expected:
        row.pop("seconds", None)
    actual = build()
    if actual != expected:
        raise ArithmeticError("An exact shortcut diagnostic changed.")
    print(f"{len(actual)} exact shortcut exclusions; no integral values inferred.")
