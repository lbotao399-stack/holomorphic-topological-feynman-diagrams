"""Independent strict-convergence and rational-assembly review.

Only the standard library and archived numbers are used. No original
reconstruction, scalar-integration or assembly implementation is imported.
The geometric reconstruction and physical colors have separate replays.
"""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def add(*polynomials):
    answer = defaultdict(Fraction)
    for polynomial in polynomials:
        for power, value in polynomial.items():
            answer[power] += value
    return {power: value for power, value in answer.items() if value}


def multiply(left, right):
    answer = defaultdict(Fraction)
    for (a, b), x in left.items():
        for (c, d), y in right.items():
            answer[a+c, b+d] += x*y
    return {power: value for power, value in answer.items() if value}


def scale(polynomial, value):
    return {power: coefficient*value for power, coefficient in polynomial.items()
            if coefficient*value}


def serialize(polynomial):
    return [[list(power), str(value)] for power, value in sorted(polynomial.items())]


def calculate():
    by_core = defaultdict(set)
    scalar_sum = defaultdict(lambda: [Fraction(), Fraction()])
    coefficients = modes = 0
    hashes = {}
    for index in range(50):
        path = HERE / "numerators" / f"graph{index:02}.json.gz"
        archive = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(archive).hexdigest()
        data = json.loads(gzip.decompress(archive))
        core = tuple(tuple(edge) for edge in data["edges"])
        modes += len(data["mode_receipts"])
        for record in data["coefficients"]:
            for powers, coefficient in record["terms"]:
                assert coefficient
                coefficients += 1
                alpha = tuple(a+b+1 for a, b in
                              zip(powers, data["chain_degrees"]))
                assert len(alpha) == 9 and min(alpha) > 0 and sum(alpha) == 26
                by_core[core].add(alpha)
        path = HERE / "values" / f"graph{index:02}.json"
        archive = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(archive).hexdigest()
        data = json.loads(archive)
        for rank, pair in data["color_rank_values"].items():
            for channel, value in enumerate(pair):
                scalar_sum[int(rank)][channel] += Fraction(value)

    inequalities = 0
    worst = Fraction(100)
    core_records = []
    for edges, alphas in by_core.items():
        vertex_count = 1 + max(vertex for edge in edges for vertex in edge)
        cyclic_subsets = 0
        core_worst = Fraction(100)
        for mask in range(1, (1 << 9)-1):
            parent = list(range(vertex_count))
            loops = 0

            def find(vertex):
                while parent[vertex] != vertex:
                    vertex = parent[vertex]
                return vertex

            selected = []
            for edge, (a, b) in enumerate(edges):
                if mask >> edge & 1:
                    selected.append(edge)
                    a, b = find(a), find(b)
                    if a == b:
                        loops += 1
                    else:
                        parent[a] = b
            if not loops:
                continue  # Positive alpha already proves the acyclic inequalities.
            minimum = min(2*sum(alpha[edge] for edge in selected)
                          for alpha in alphas)
            assert minimum > 13*loops, (edges, selected, minimum, loops)
            margin = Fraction(minimum-13*loops, 2)
            core_worst = min(core_worst, margin)
            inequalities += len(alphas)
            cyclic_subsets += 1
        worst = min(worst, core_worst)
        core_records.append({"edges": edges, "distinct_monomials": len(alphas),
                             "proper_cyclic_subsets": cyclic_subsets,
                             "minimum_margin": str(core_worst)})

    # Polynomial keys are powers of N and pi^2. These are ordinary exact
    # multiplications of the established lower couplings and tree/theta values.
    lower_two = {(0, 0): Fraction(-1, 2), (2, 0): Fraction(-3, 20)}
    lower_three = {(0, 0): Fraction(-1, 6), (2, 0): Fraction(-1, 15)}
    lower_four = {(0, 0): Fraction(1, 24),
                  (2, 0): Fraction(1102559, 5443200),
                  (2, 1): Fraction(-35701, 1935360),
                  (4, 0): Fraction(4216, 212625),
                  (4, 1): Fraction(-130727, 92897280)}
    trees = add(scale(lower_four, 14),
                scale(multiply(lower_two, lower_three), -4))
    theta = add(multiply(lower_three, {(2, 0): Fraction(-557, 3960)}),
                multiply(lower_two, {(2, 0): Fraction(-8821, 249480)}),
                multiply({(2, 0): Fraction(-1, 4)},
                         {(2, 0): Fraction(6101, 249480),
                          (0, 0): Fraction(-5491, 20790)}))
    four_loops = {(rank, channel): value for rank, pair in scalar_sum.items()
                  for channel, value in enumerate(pair) if value}
    fifth = scale(add(trees, theta, four_loops), Fraction(1, 30))
    expected = {(0, 0): Fraction(1, 120),
                (2, 0): Fraction(-98477, 3991680),
                (2, 1): Fraction(64649, 21288960),
                (4, 0): Fraction(53281, 3402000),
                (4, 1): Fraction(-130727, 92897280)}
    assert fifth == expected
    for path in (Path(__file__), HERE / "known_terms.json",
                 ROOT / "notes/5d-cs-all-orders/sections/all_orders.tex"):
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    return {
        "all_original_graphs": 50,
        "source_color_modes": modes,
        "nonzero_resistance_coefficients": coefficients,
        "distinct_scalar_monomials": sum(map(len, by_core.values())),
        "strict_proper_cyclic_subset_checks": inequalities,
        "minimum_convergence_margin": str(worst),
        "core_records": core_records,
        "polynomial_key_order": ["power of N", "power of pi^2"],
        "four_loop_sum_divided_by_pi_squared": serialize(four_loops),
        "tree_plus_theta_divided_by_30": serialize(scale(add(trees, theta), Fraction(1, 30))),
        "i5_divided_by_a_epsilon_pi_nu_squared": serialize(fifth),
        "input_sha256": hashes,
        "scope": "Complete scalar convergence and exact coefficient assembly; full cubic determination uses the existing original-theory closedness and invariant cohomology proof.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = calculate()
    path = HERE / "independent_convergence.json"
    if args.write:
        path.write_text(json.dumps(actual, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == json.loads(json.dumps(actual))
    print(json.dumps({key: value for key, value in actual.items()
                      if key not in ("input_sha256", "core_records")}, sort_keys=True))
