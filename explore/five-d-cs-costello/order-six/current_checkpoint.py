"""Combine only the fully integrated original sixth-order sectors.

The original tree and theta archives remain immutable.  The new complete
series-parallel sector is added with the established determining divisor.
The remaining graph sectors are explicit and are never assigned zero.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json

import sympy as sp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
N, pi2 = sp.symbols("N pi2")


def expression(value):
    return sp.sympify(value, locals={"N": N, "pi2": pi2})


def calculate():
    fifth_path = HERE.parent / "order-five/assembly.json"
    theta_path = HERE / "degree_4.json"
    series_path = HERE / "series-parallel/values.json"
    census_path = HERE / "census/graphs_10.json"
    color_path = HERE / "census/six_loop_colors.json"
    fifth, theta, series, census, colors = [json.loads(path.read_text()) for path in
                                           (fifth_path, theta_path, series_path,
                                            census_path, color_path)]
    # The complete missing (1,5) tree equals 34 a i5; the original Wick
    # dictionary gives 34 a^2/(epsilon*pi*nu) = -17 N^2/2.
    trees = sp.expand(expression(theta["normalized_known_tree_detector"])
                      - sp.Rational(17, 2) * N**2
                      * expression(fifth["i5_divided_by_a_epsilon_pi_nu_squared"]))
    if trees != expression(fifth["order_six_complete_tree_detector_divided_by_epsilon_pi_nu_cubed"]):
        raise ArithmeticError("The original complete sixth-order tree assembly changed.")
    tree_and_theta = sp.expand((trees + expression(theta["normalized_known_theta_detector"])) / 64)
    if tree_and_theta != expression(fifth["order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed"]):
        raise ArithmeticError("The original complete tree and theta assembly changed.")
    series_value = sum(sp.Rational(value) * N**int(rank) for rank, value in
                       series["total_divided_by_epsilon_pi_nu_cubed"].items())
    integrated = sp.expand(tree_and_theta + series_value / 64)
    if len(census) != len(colors) or [row["graph"] for row in colors] != list(range(len(census))):
        raise ArithmeticError("The complete six-loop color census changed.")
    inputs = (Path(__file__), fifth_path, theta_path, series_path, census_path, color_path)
    return {
        "pass": True,
        "scope": "Complete trees, both complete theta sectors and all three complete series-parallel four-loop sectors on the unchanged determining input; not the complete i6 coefficient.",
        "determining_divisor": 64,
        "known_detector_divided_by_64_epsilon_pi_nu_cubed": str(integrated),
        "known_rank_coefficients": {str(rank): str(integrated.coeff(N, rank)) for rank in (0, 2, 4, 6)},
        "remaining_four_loop_graphs": 50 - series["original_graphs"],
        "remaining_four_loop_vertex_placements": 2750 - series["original_vertex_placements"],
        "original_six_loop_graphs": len(census),
        "six_loop_scalar_graphs_with_nonzero_full_color": sum(bool(row["bare"]) for row in colors),
        "six_loop_graphs_with_identically_zero_full_color": sum(not row["bare"] for row in colors),
        "full_i6_computed": False,
        "input_sha256": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                         for path in inputs},
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = calculate()
    target = HERE / "current_checkpoint.json"
    content = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        target.write_text(content)
    elif target.read_text() != content:
        raise ArithmeticError("The complete known-sector checkpoint changed.")
    print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
