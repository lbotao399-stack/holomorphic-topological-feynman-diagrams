"""Independent original-Laplacian checks of the complete nineteen-edge density."""

from argparse import ArgumentParser
from fractions import Fraction
from math import prod
import json
import random

from flint import fmpq, fmpq_mat

from geometry import (HERE, SELECTED, child_graph, lifted_sources, orientation,
                      parent_graph, split_times)
from fixture import original_sources
from htk import brute
from htk.catalog import tight_ok


def rational(value):
    value = Fraction(value)
    return fmpq(value.numerator, value.denominator)


def original_cofactors(graph, times, sources):
    """Ground all original vertices and evaluate every omitted-edge minor.

    No series elimination, core sampler, parent period, or source reduction
    enters this calculation. The Kirchhoff polynomial is recovered from the
    grounded vertex Laplacian, independently of the cycle-space determinant.
    """
    times = list(map(rational, times))
    h, root = len(sources[0]), graph.root
    laplacian = fmpq_mat(root, root)
    for (tail, head), resistance in zip(graph.edges, times):
        conductance = 1 / resistance
        if tail < root:
            laplacian[tail, tail] += conductance
        if head < root:
            laplacian[head, head] += conductance
        if tail < root and head < root:
            laplacian[tail, head] -= conductance
            laplacian[head, tail] -= conductance
    prescribed = fmpq_mat([[rational(value) for value in row] for row in sources[:root]])
    potential = laplacian.solve(prescribed)
    currents = []
    for (tail, head), resistance in zip(graph.edges, times):
        currents.append([((potential[tail, j] if tail < root else 0)
                          - (potential[head, j] if head < root else 0)) / resistance
                         for j in range(h)])
    U = laplacian.det() * prod(times)
    cycle = graph.cycle_matrix()
    values = []
    for omitted in range(graph.ne):
        minor = fmpq_mat([[cycle[r][e] * currents[e][j]
                          for e in range(graph.ne) if e != omitted]
                         for j in range(h) for r in range(graph.loops)])
        values.append((-1)**omitted * minor.det() / (times[omitted] * U**h))
    if any(value != values[0] for value in values):
        raise ArithmeticError("Original projective cofactors disagree between omitted edges")
    if not brute.check_kirchhoff(graph, list(map(Fraction, map(str, times))), sources,
                                 [[Fraction(str(value)) for value in row] for row in currents]):
        raise ArithmeticError("An original current violates a vertex or cycle equation")
    return values[0], U, currents


def calculate():
    parent, child = parent_graph(), child_graph()
    if not parent.tight(2) or not child.tight(3) or not tight_ok(child.to_networkx(), 3):
        raise ArithmeticError("The original nineteen-edge graph is not admissible")
    if child.sigma(list(range(13))) != orientation():
        raise ArithmeticError("The original incidence orientation changed")
    rng = random.Random(61319)
    second = [[Fraction(rng.randrange(-4, 5), rng.randrange(1, 4)) for _ in range(2)]
              for _ in range(7)]
    second.append([-sum(row[j] for row in second) for j in range(2)])
    sources = [original_sources(), second]
    time_rows = [[Fraction(i + 2, i + 1) for i in range(13)],
                 [Fraction(2 + i % 5, 1 + i % 3) for i in range(13)]]
    ratio_rows = [[Fraction(i + 1, 8) for i in range(6)],
                  [Fraction(7 - i, 9) for i in range(6)]]
    charges_rows = [[1] * 6, [2, -1, 3, Fraction(5, 2), Fraction(-2, 3), 4],
                    [1, 2, 3, 0, -2, 4]]
    old_third = [Fraction(2 * i - 5, i + 1) for i in range(7)]
    records = []
    current_comparisons = 0
    for source_index, row in enumerate(sources):
        for time_index, times in enumerate(time_rows):
            density, U, currents = original_cofactors(parent, times, row)
            if not density:
                raise ArithmeticError("A nondegenerate parent control unexpectedly vanished")
            if Fraction(str(density)) != brute.density(parent, times, row).rational():
                raise ArithmeticError("The separate original-density evaluator disagrees")
            for charge_index, charges in enumerate(charges_rows):
                lifted = lifted_sources(row, charges, old_third)
                expected = orientation() * prod(map(rational, charges)) * density / U
                for ratio_index, ratios in enumerate(ratio_rows):
                    values = split_times(times, ratios)
                    actual, child_U, child_currents = original_cofactors(child, values, lifted)
                    if actual != expected or child_U != U:
                        raise ArithmeticError("The original child cofactor disagrees with the cotree identity")
                    for edge in range(13):
                        for j in range(2):
                            if child_currents[edge][j] != currents[edge][j]:
                                raise ArithmeticError("An original first-component current was lost")
                            current_comparisons += 1
                    for index, edge in enumerate(SELECTED):
                        for j in range(2):
                            if child_currents[13 + index][j] != currents[edge][j]:
                                raise ArithmeticError("An appended segment lost its original current")
                            current_comparisons += 1
                        if child_currents[13 + index][2] - child_currents[edge][2] != rational(charges[index]):
                            raise ArithmeticError("The inserted charge is missing from the original vertex equation")
                    records.append(dict(source=source_index, times=time_index, charges=charge_index,
                                        fractions=ratio_index, child_density=str(actual)))
    # The new line may have any nonzero direction: this nonsingular source
    # frame has determinant two. Every one of the six cycle-row blocks picks
    # up the determinant, so the full density must acquire 2**6.
    row = lifted_sources(original_sources(), charges_rows[1], old_third)
    matrix = ((1, 1, 0), (0, 1, 1), (1, 0, 1))
    transformed = [[sum(value[k] * matrix[k][j] for k in range(3)) for j in range(3)]
                   for value in row]
    values = split_times(time_rows[0], ratio_rows[0])
    original, _, _ = original_cofactors(child, values, row)
    transformed_value, _, _ = original_cofactors(child, values, transformed)
    if transformed_value != 64 * original:
        raise ArithmeticError("The original three-coordinate density violates source covariance")
    # Dependence of the first two old source directions kills the parent
    # determinant even when the complete child source space is three-dimensional.
    dependent = [[i - 3, 2 * (i - 3)] for i in range(7)] + [[0, 0]]
    dependent[-1] = [-sum(v[j] for v in dependent[:-1]) for j in range(2)]
    zero, _, _ = original_cofactors(child, values, lifted_sources(dependent, charges_rows[0], old_third))
    if zero:
        raise ArithmeticError("The dependent parent source family did not extend polynomially")
    return dict(schema="six-loop-three-dimensional-original-cofactors-v1",
                original_child_edges=list(map(list, child.edges)),
                all_induced_vertex_subsets_checked=(1 << child.nv) - child.nv - 1,
                density_cases=len(records), omitted_edge_cofactors=19 * (len(records) + 3),
                original_current_components_checked=current_comparisons,
                complete_density_values=records,
                source_frame_determinant=2, source_frame_multiplier=64,
                arbitrary_old_third_components=[str(value) for value in old_third],
                dependent_sources_zero=True, zero_inserted_charge_zero=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = calculate()
    path = HERE / "geometric_checks.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_text()):
        raise ArithmeticError("The independent original-graph checks changed")
    print(f"{result['density_cases']} complete densities, {result['omitted_edge_cofactors']} original cofactors;")
    print(f"{result['original_current_components_checked']} original current components and all induced-subgraph bounds pass.")


if __name__ == "__main__":
    main()
