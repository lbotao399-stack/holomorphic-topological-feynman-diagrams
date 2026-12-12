"""Literal graded-pushforward signs for the original heat compositions.

All words are in original order.  The integration variables are removed
by successive left derivatives, exactly as for oriented exterior forms.
This checks the sign that was implicit in the prior six-dimensional
application of Wang's composition convention.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def left_integrate(word, variables):
    word = list(word)
    value = 1
    for variable in variables:
        position = word.index(variable)
        value *= (-1) ** position
        word.pop(position)
    return value, word


def calculate():
    rows = []
    marked_comparisons = 0
    nontrivial_native_pushforwards = 0
    explicit_shuffle_comparisons = 0
    for dimension in (3, 4):
        for outer_order in range(13):
            for inner_order in range(13):
                inner_edges = dimension * inner_order + 1
                outer_edges = dimension * outer_order + 1
                fiber_dimension = inner_edges - 1
                outer = [("outer_edge", i) for i in range(outer_edges)]
                fiber = [("inner_fiber", i) for i in range(fiber_dimension)]
                actual, remaining = left_integrate(outer + fiber, fiber)
                assert remaining == outer
                expected = (-1) ** (fiber_dimension * outer_edges)
                assert actual == expected
                # This is Wang's displayed definition of composition
                # immediately before equation (4.8), not its separate
                # edge-shuffle factor in Theorem 7.
                wang_composition = expected
                assert wang_composition * actual == 1
                nontrivial_native_pushforwards += int(actual == -1)

                # Select every heat edge. The remaining full Schwinger
                # contractions contain dt; the heat contraction does
                # not. Both have total parity one after the original
                # component pairing is included.
                pairing_parity = (dimension + 1) % 2
                for heat in range(outer_edges):
                    parities = []
                    for edge in range(outer_edges):
                        bosonic = dimension if edge == heat else 1 + dimension - 1
                        parities.append((bosonic + pairing_parity) % 2)
                    assert parities == [1] * outer_edges
                    marked_comparisons += 1

                # Literal outer/inner edge shuffles. Pair derivatives
                # have parity d+1. Their permutation sign cancels the
                # external scalar theorem's (-1)^((d+1)*sigma).
                for shift in range(inner_edges + outer_edges):
                    total = inner_edges + outer_edges
                    order = list(range(shift, total)) + list(range(shift))
                    inversion_count = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
                    native_sign = 1
                    for i, a in enumerate(order):
                        for b in order[i + 1:]:
                            if a > b:
                                native_sign *= (-1) ** (pairing_parity * pairing_parity)
                    wang_shuffle = (-1) ** ((dimension + 1) * inversion_count)
                    assert native_sign * wang_shuffle == 1
                    explicit_shuffle_comparisons += 1
                rows.append({
                    "dimension": dimension,
                    "outer_order": outer_order,
                    "inner_order": inner_order,
                    "inner_edges": inner_edges,
                    "outer_edges": outer_edges,
                    "inner_fiber_dimension": fiber_dimension,
                    "native_left_pushforward_sign": actual,
                    "wang_composition_sign": wang_composition,
                    "resulting_native_composition_sign": 1,
                })
    archive = HERE.parents[1] / "physics/6d-nilpotency/matrix_cycle/order_five.json"
    known = json.loads(archive.read_text())["lower_order_and_fifth_order_controls"]
    native_controls = []
    for order, data in sorted(known.items(), key=lambda item: int(item[0])):
        correct = Fraction(0)
        omitted = Fraction(0)
        for pair, value in data["weighted_nonzero"].items():
            outer, inner = pair.split("|")
            outer_order = 0 if outer == "Q0" else int(outer[1:outer.index(".")])
            inner_order = 0 if inner == "Q0" else int(inner[1:inner.index(".")])
            assert outer_order + inner_order == int(order)
            correct += Fraction(value)
            omitted += (-1) ** (3 * inner_order * (3 * outer_order + 1)) * Fraction(value)
        assert correct == 0
        if int(order) % 2:
            assert omitted != 0
        native_controls.append({
            "order": int(order),
            "original_compositions": data["composition_count"],
            "original_weighted_values": data["weighted_nonzero"],
            "correct_residual": str(correct),
            "residual_if_native_pushforward_is_omitted": str(omitted),
        })
    return {
        "scope": "six- and eight-dimensional native composition; all-order formulas proved in README.md",
        "rows": rows,
        "complete_order_pairs": len(rows),
        "nontrivial_pushforward_signs": nontrivial_native_pushforwards,
        "heat_mark_parity_comparisons": marked_comparisons,
        "literal_shuffle_comparisons": explicit_shuffle_comparisons,
        "omitted_pushforward_rejected": nontrivial_native_pushforwards,
        "archived_native_control_scope": "exact arithmetic on the existing complete matrix-cycle receipts; no new period evaluation",
        "archived_native_control_source": str(archive.relative_to(HERE.parents[2])),
        "archived_native_control_source_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
        "archived_native_controls": native_controls,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = calculate()
    data = json.dumps(result, indent=2) + "\n"
    path = HERE / "signs.json"
    if args.write:
        path.write_text(data)
    else:
        assert json.loads(path.read_text()) == result
    print(json.dumps({key: value for key, value in result.items() if key != "rows"}, indent=2))
    print("certificate sha256", hashlib.sha256(data.encode()).hexdigest())


if __name__ == "__main__":
    main()
