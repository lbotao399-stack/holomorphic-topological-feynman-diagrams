"""Original current responses at a collision face, over Q(delta).

The direct calculation inverts the original grounded Laplacian.  The
comparison calculation independently contracts the vertex set and solves
the internal Kirchhoff problem with every injected current retained.
Every original source column and every original edge are compared.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
from random import Random
import time

import sympy as sp

HERE = Path(__file__).resolve().parent


def encode(matrix):
    return [[str(sp.cancel(value)) for value in row] for row in matrix.tolist()]


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def incidence(vertices, edges, root):
    keep = [vertex for vertex in vertices if vertex != root]
    return sp.Matrix([[int(a == vertex) - int(b == vertex)
                       for vertex in keep] for a, b in edges]), keep


def original_limit(matrix, delta):
    result = []
    for value in matrix:
        value = sp.cancel(value)
        numerator, denominator = sp.fraction(value)
        # cancellation is performed over Q[delta] before evaluation;
        # finite native edge currents must have no surviving delta pole.
        assert denominator.subs(delta, 0) != 0
        result.append(numerator.subs(delta, 0) / denominator.subs(delta, 0))
    return sp.Matrix(matrix.rows, matrix.cols, result)


def case(dimension, contains_root, seed):
    rng = Random(seed)
    length = dimension + 1
    vertices = list(range(2 * dimension + 1))
    root = 2 * dimension
    if contains_root:
        inside = [root, *range(dimension)]
        anchor = root
        outside_cycle = [0, *range(dimension, 2 * dimension), root]
        # The exterior polygon attaches at two different original inner
        # vertices, so transferred internal currents cannot be omitted.
        outside_edges = list(zip(outside_cycle, outside_cycle[1:]))
    else:
        inside = list(range(length))
        anchor = 0
        outside_cycle = [1, *range(length, 2 * dimension + 1), 0]
        outside_edges = list(zip(outside_cycle, outside_cycle[1:]))
    inside_edges = list(zip(inside, inside[1:] + inside[:1]))
    edges = inside_edges + outside_edges
    assert len(edges) == 2 * length
    native, kept = incidence(vertices, edges, root)
    delta = sp.Symbol("delta", positive=True)
    times_inside = [sp.Rational(rng.randrange(1, 6), rng.randrange(1, 4))
                    for _ in inside_edges]
    times_outside = [sp.Rational(rng.randrange(1, 6), rng.randrange(1, 4))
                     for _ in outside_edges]
    times = [delta * value for value in times_inside] + times_outside
    weights = sp.diag(*[1 / value for value in times])
    laplacian = native.T * weights * native
    inverse = laplacian.inv(method="DM")
    original = (weights * native * inverse).applyfunc(sp.cancel)
    limit = original_limit(original, delta)

    # Independent quotient graph and its complete source aggregation.
    quotient_vertices = [vertex for vertex in vertices if vertex not in inside]
    quotient_vertices.append(anchor)
    quotient_vertices.sort()
    contract = lambda vertex: anchor if vertex in inside else vertex
    quotient_edges = [(contract(a), contract(b)) for a, b in outside_edges]
    quotient, quotient_kept = incidence(quotient_vertices, quotient_edges, root)
    aggregate = sp.zeros(len(quotient_kept), len(kept))
    for row, vertex in enumerate(quotient_kept):
        for column, old in enumerate(kept):
            aggregate[row, column] = int(contract(old) == vertex)
    quotient_weights = sp.diag(*[1 / value for value in times_outside])
    quotient_laplacian = quotient.T * quotient_weights * quotient
    outer = quotient_weights * quotient * quotient_laplacian.inv() * aggregate

    # The internal source is lambda_v minus the original exterior
    # divergence, before any anchor equation is dropped.
    inside_native, inside_kept = incidence(inside, inside_edges, anchor)
    injection = sp.zeros(len(inside_kept), len(kept))
    for row, vertex in enumerate(inside_kept):
        injection[row, kept.index(vertex)] = 1
        for edge_index, (a, b) in enumerate(outside_edges):
            injection[row, :] -= (int(a == vertex) - int(b == vertex)) * outer[edge_index, :]
    inside_weights = sp.diag(*[1 / value for value in times_inside])
    inside_laplacian = inside_native.T * inside_weights * inside_native
    inner = inside_weights * inside_native * inside_laplacian.inv() * injection
    expected = inner.col_join(outer)
    assert limit == expected

    def independent_response(inside_times, outside_times):
        other_outer_weights = sp.diag(*[1 / value for value in outside_times])
        other_outer = (other_outer_weights * quotient
                       * (quotient.T * other_outer_weights * quotient).inv(method="DM")
                       * aggregate)
        other_injection = sp.zeros(len(inside_kept), len(kept))
        for row, vertex in enumerate(inside_kept):
            other_injection[row, kept.index(vertex)] = 1
            for edge_index, (a, b) in enumerate(outside_edges):
                other_injection[row, :] -= (int(a == vertex) - int(b == vertex)) * other_outer[edge_index, :]
        other_inner_weights = sp.diag(*[1 / value for value in inside_times])
        other_inner = (other_inner_weights * inside_native
                       * (inside_native.T * other_inner_weights * inside_native).inv(method="DM")
                       * other_injection)
        return other_inner.col_join(other_outer)

    # Current derivatives with every original source column retained.
    # This is the derivative of the ORIGINAL inverse, independently of
    # the quotient/internal comparison above.
    edge_response = original * native.T
    derivatives = []
    for edge_index, time_value in enumerate(times):
        column = edge_response[:, edge_index]
        column[edge_index] -= 1
        derivative = column * original[edge_index, :] / time_value
        if edge_index < length:
            derivative *= delta
        derivative_limit = original_limit(derivative, delta)
        # Differentiate the independently contracted rational formula,
        # retaining the derivative of the injected exterior current.
        variable = sp.Symbol("resistance", positive=True)
        varied_inside, varied_outside = times_inside[:], times_outside[:]
        if edge_index < length:
            varied_inside[edge_index] = variable
            value = times_inside[edge_index]
        else:
            varied_outside[edge_index - length] = variable
            value = times_outside[edge_index - length]
        comparison = independent_response(varied_inside, varied_outside)
        comparison = comparison.applyfunc(lambda entry: sp.diff(sp.cancel(entry), variable).subs(variable, value))
        assert derivative_limit == comparison
        derivatives.append(derivative_limit)
    for derivative in derivatives[:length]:
        assert derivative[length:, :] == sp.zeros(length, len(kept))

    # Adapted cotrees consist of one edge in each polygon.  Fix the last
    # resistance in each polygon and keep ALL free holomorphic sources.
    # A generic nonzero exact assignment tests the complete boundary
    # wedge, including its nonzero mixed derivative block.
    outer_cotree = 2 * length - 1
    inner_cotree = length - 1
    free_edges = list(range(length, 2 * length - 1)) + list(range(length - 1))
    for source_attempt in range(1, 11):
        sources = sp.Matrix([[rng.randrange(-4, 5) for _ in range(dimension)]
                             for _ in kept])
        blocks = []
        for cotree in (outer_cotree, inner_cotree):
            blocks.append(sp.Matrix.hstack(*[(derivatives[edge] * sources)[cotree, :].T
                                             for edge in free_edges]))
        jacobian = blocks[0].col_join(blocks[1])
        assert jacobian[:dimension, dimension:] == sp.zeros(dimension)
        outer_factor = jacobian[:dimension, :dimension].det()
        inner_factor = jacobian[dimension:, dimension:].det()
        complete = jacobian.det()
        assert complete == outer_factor * inner_factor
        if complete != 0:
            break
    assert complete == outer_factor * inner_factor
    assert complete != 0
    assert jacobian[dimension:, :dimension] != sp.zeros(dimension)

    # Original sorted cotree and its ORIGINAL incidence orientation.
    # The face calculation above orders the outer cycle before the inner
    # cycle. Transport the full form, including sigma_T in odd dimension.
    cotree = [inner_cotree, outer_cotree]
    tree = [edge for edge in range(len(edges)) if edge not in cotree]
    tree_incidence = native[tree, :]
    sigma = permutation_sign(tree + cotree) * tree_incidence.det()
    assert sigma in (-1, 1)
    canonical_cycles = sp.zeros(2, len(edges))
    tree_coefficients = -native[cotree, :] * tree_incidence.inv()
    for column, edge in enumerate(tree):
        canonical_cycles[:, edge] = tree_coefficients[:, column]
    for column, edge in enumerate(cotree):
        canonical_cycles[column, edge] = 1
    assert canonical_cycles * native == sp.zeros(2, len(kept))
    canonical_jacobian = jacobian[dimension:, :].col_join(jacobian[:dimension, :])
    original_form = sigma ** dimension * canonical_jacobian.det()
    orientation_controls = []
    for change in (sp.Matrix([[0, 1], [1, 0]]),
                   sp.Matrix([[1, 2], [0, 1]]),
                   sp.Matrix([[1, 0], [1, -1]])):
        determinant = change.det()
        assert determinant in (-1, 1)
        changed_cycles = change * canonical_cycles
        assert changed_cycles * native == sp.zeros(2, len(kept))
        changed_jacobian = sp.kronecker_product(change.inv().T, sp.eye(dimension)) * canonical_jacobian
        changed_sigma = sigma * determinant
        changed_form = changed_sigma ** dimension * changed_jacobian.det()
        assert changed_form == original_form
        orientation_controls.append({
            "cycle_change": encode(change),
            "cycle_change_determinant": str(determinant),
            "changed_sigma": str(changed_sigma),
            "changed_form": str(changed_form),
        })

    # An omitted boundary injection changes the full original-current
    # response.  This control detects the precise face-factorization
    # mistake that would discard external attachments to an inner vertex.
    uninjected = sp.zeros(len(inside_kept), len(kept))
    for row, vertex in enumerate(inside_kept):
        uninjected[row, kept.index(vertex)] = 1
    wrong = inside_weights * inside_native * inside_laplacian.inv() * uninjected
    assert wrong != inner

    return {
        "dimension": dimension,
        "contains_original_root": contains_root,
        "root": root,
        "vertices": vertices,
        "edges": edges,
        "inside_vertices": inside,
        "inside_anchor": anchor,
        "source_column_vertices": kept,
        "times_inside": [str(value) for value in times_inside],
        "times_outside": [str(value) for value in times_outside],
        "all_source_response": encode(limit),
        "injected_source_response": encode(injection),
        "current_derivatives": [encode(value) for value in derivatives],
        "sources_for_boundary_wedge": encode(sources),
        "source_assignments_tried_for_nonzero_wedge": source_attempt,
        "boundary_jacobian": encode(jacobian),
        "outer_wedge": str(outer_factor),
        "inner_wedge": str(inner_factor),
        "complete_wedge": str(complete),
        "original_sorted_tree_edges": tree,
        "original_sorted_cotree_edges": cotree,
        "original_cycle_matrix": encode(canonical_cycles),
        "original_sigma_T": str(sigma),
        "original_oriented_boundary_form": str(original_form),
        "cycle_orientation_controls": orientation_controls,
        "response_entries": limit.rows * limit.cols,
        "derivative_entries": sum(value.rows * value.cols for value in derivatives),
        "omitted_injection_rejected": True,
    }


def calculate():
    results = []
    for dimension in (3, 4):
        for contains_root in (True, False):
            start = time.monotonic()
            result = case(dimension, contains_root, 63100 + 10 * dimension + contains_root)
            results.append(result)
            print(f"dimension {dimension}, root inside {contains_root}: "
                  f"{result['response_entries']} response entries, "
                  f"{result['derivative_entries']} derivative entries; "
                  f"nonzero wedge; {time.monotonic()-start:.3f}s", flush=True)
    return {
        "status": "exact",
        "method": "original rational Laplacian over Q(delta), independent quotient and injected Kirchhoff solves",
        "cases": results,
        "all_source_response_entries": sum(value["response_entries"] for value in results),
        "all_source_derivative_entries": sum(value["derivative_entries"] for value in results),
        "nonzero_complete_boundary_wedges": len(results),
        "omitted_injection_controls": len(results),
        "original_cycle_orientation_controls": sum(len(value["cycle_orientation_controls"]) for value in results),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(calculate()))
    path = HERE / "checks.json"
    data = json.dumps(result, indent=2) + "\n"
    if args.write:
        path.write_text(data)
    else:
        assert json.loads(path.read_text()) == result
    print(f"certificate sha256 {hashlib.sha256(data.encode()).hexdigest()}")


if __name__ == "__main__":
    main()
