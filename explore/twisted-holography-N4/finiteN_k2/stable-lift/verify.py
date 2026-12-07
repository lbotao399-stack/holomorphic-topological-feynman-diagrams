"""Replay the finite-flavour lifting calculation and its rank-two application."""

import argparse
from fractions import Fraction
from itertools import permutations, product
import json

from descent import classical, endpoint, lift
from endpoint_check import differential_checks, native_checks
from matrix_check import rectangular_check
from polarized import add, cycles, delta, extend, homotopy, primitive
from primary import BETA, GAMMA, HERE, primary_checks
from products import product_ranks


def terminal_checks():
    operators, gram_checks = 0, 0
    for n in range(1, 5):
        k = n
        orders = list(permutations(range(n)))
        for tags in product("xyh", repeat=n):
            marks = "".join(tags)
            # Left translation relabels columns transitively, fixing the marks on rows.
            unit = {(orders[0], marks): 1}
            assert not delta(delta(unit, k, 2), k, 2)
            row = delta(homotopy(unit, k), k, 2, keep_y_degree=True)
            extend(row, homotopy(delta(unit, k, 2, keep_y_degree=True), k))
            assert row == (unit if marks != "y" * n else {})
            operators += 2
        for rank in (1, 2, 3):
            sol, rest = primitive({(orders[0], "x" * n): 1}, k, rank)
            check = delta(sol, k, rank)
            extend(check, rest)
            assert check == {(orders[0], "x" * n): 1}
            # Undo the flavour Gram factor and compare every column with the
            # physical trace of the corresponding permutation on (C^rank)^n.
            native = {}
            for (p, _), v in rest.items():
                for q in orders:
                    loops = len(cycles(q))
                    add(
                        native,
                        tuple(p[i] for i in q),
                        v * (-1) ** (n - loops) * k**loops,
                    )
            assert native == {p: (-1) ** n * rank ** len(cycles(p)) for p in orders}
            gram_checks += len(orders)
    return dict(homotopy_and_square=operators, gram_entries=gram_checks)


def inverse_checks():
    # Divided differences for every star size that occurs in the level-36 construction.
    entries = 0
    for r in range(18):
        for eigenvalue in range(-r, r + 1):
            divided, value = 0, 1
            for root in range(-r, r + 1):
                divided = value + (eigenvalue - root) * divided
                value *= 18 - root
            assert Fraction(divided, value) * (18 - eigenvalue) == 1
            entries += 1
    return entries


def complete_small_lifts():
    tests = []
    for k, word in ((3, (BETA[2], GAMMA[2])), (4, (BETA[2], BETA[0]))):
        columns = lift({(word,): 1}, k, 1)
        for lower, upper in zip(columns, columns[1:]):
            row = classical(lower)
            assert row
            extend(row, endpoint(upper, delta, k, 1))
            assert not row
        assert not classical(columns[-1])
        tests.append(
            dict(
                flavours=k,
                terms_per_antifield_degree=[len(row) for row in columns],
                residual=0,
            )
        )
    return tests


def replay():
    rows = dict(
        polarized=terminal_checks(),
        level_36_inverse_values=inverse_checks(),
        native_trace_identities=native_checks(),
        native_operator_comparisons=differential_checks(),
        expanded_lifts=complete_small_lifts(),
        primary=primary_checks(),
        products=product_ranks(),
        general_matrices=rectangular_check(),
    )
    print(json.dumps(rows, indent=2))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    path = HERE / "checks.json"
    data = json.dumps(replay(), indent=2) + "\n"
    if options.write:
        path.write_text(data)
    elif data != path.read_text():
        raise ArithmeticError("The stable brane certificate differs.")
