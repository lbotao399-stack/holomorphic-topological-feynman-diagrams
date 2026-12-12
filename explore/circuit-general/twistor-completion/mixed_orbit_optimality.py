"""Exhaust the twenty original symmetry orbits over exact rational numbers."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import comb
from pathlib import Path

from flint import fmpq, fmpq_mat

from mixed_orbit_cubature import ORBIT_WEIGHTS
from htk.dirichlet import simplex_rule

HERE = Path(__file__).resolve().parent


def rational(value):
    return fmpq(value.numerator, value.denominator)


def run():
    grouped = defaultdict(list)
    for index, (point, _) in enumerate(simplex_rule(2, 4).nodes):
        grouped[tuple(sorted(point[0]))].append(index)
    orbits = sorted(grouped.items())
    rows = ([(0, k) for k in range(5)] + [(degree, k) for degree in (2, 3) for k in range(4)]
            + [(4, k) for k in range(3)])
    columns = [(orbit, support) for orbit in range(4) for support in range(5)]
    integrals = {0: Fraction(1, 2), 2: Fraction(1, 8), 3: Fraction(1, 120), 4: Fraction(1, 30)}

    def triangle(point, degree):
        second = sum(point[i] * point[j] for i, j in combinations(range(3), 2))
        return (Fraction(1) if degree == 0 else second if degree == 2
                else point[0] * point[1] * point[2] if degree == 3 else second**2)

    matrix = fmpq_mat([[rational(triangle(orbits[orbit][0], degree)
                                * Fraction(comb(support, k), comb(4, k)))
                       for orbit, support in columns] for degree, k in rows])
    target = fmpq_mat([[rational(integrals[degree] * Fraction(5, 9)**k)] for degree, k in rows])
    costs = [len(orbits[orbit][1]) * comb(4, support) * 2**support for orbit, support in columns]
    rank = matrix.rank()
    if rank != 16:
        raise ArithmeticError("The complete moment system has unexpected rank.")
    examined, invertible, minimum, minimizers = 0, 0, 811, set()
    for keep in combinations(range(20), rank):
        examined += 1
        selected = fmpq_mat([[matrix[row, column] for column in keep] for row in range(rank)])
        try:
            solution = selected.solve(target)
        except ZeroDivisionError:
            continue
        invertible += 1
        active = tuple(column for position, column in enumerate(keep) if solution[position, 0])
        cost = sum(costs[column] for column in active)
        if cost < minimum:
            minimum, minimizers = cost, {active}
        elif cost == minimum:
            minimizers.add(active)
    published = fmpq_mat([[rational(ORBIT_WEIGHTS.get(column, Fraction(0)))] for column in columns])
    if matrix * published != target:
        raise ArithmeticError("The published rule fails the original complete moment system.")
    published_cost = sum(cost for column, cost in zip(columns, costs) if ORBIT_WEIGHTS.get(column))
    if examined != comb(20, 16) or published_cost != minimum or minimum != 378:
        raise ArithmeticError("The exact complete orbit minimization changed.")
    return {"schema": "exact_original_orbit_support_minimum_v1",
            "scope": "fully symmetric rules supported on the original twenty triangle/interval orbits",
            "orbit_columns": 20, "moment_rank": rank,
            "all_basis_subsets_examined": examined, "invertible_basis_subsets": invertible,
            "minimum_nodes": minimum, "published_nodes": published_cost,
            "minimizing_distinct_supports": len(minimizers),
            "minimizers": [[list(columns[column]) for column in support]
                           for support in sorted(minimizers)],
            "optimality_argument": "A dependent active support permits a rational weight shift that removes a nonzero column without adding any. An optimal support is therefore independent and extends to a basis. Every basis was examined, including solutions with additional zero weights."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    target = HERE / "mixed_orbit_optimality.json"
    if args.write:
        target.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(target.read_text()):
        raise ArithmeticError("The exact orbit optimality receipt changed.")
    print(json.dumps(result, indent=2))
