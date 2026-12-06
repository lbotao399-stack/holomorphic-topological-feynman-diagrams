"""Verify the complete orthogonal three-loop tensor and its independent theta insertion."""

import argparse
import json
from fractions import Fraction
import sys

from sympy import Matrix, diag, zeros

from kinematics import HERE
from orthogonal import diagonal_three_loop, graph_colours, polarize, skew_terms
from ward import compare, prepare_insertion

sys.path.insert(0, str(HERE.parent))


def rank_five_control(tensor):
    from itertools import combinations

    rotation = Matrix([[0, 1], [-1, 0]])
    basis = []
    for i, j in combinations(range(5), 2):
        x = zeros(5)
        x[i, j], x[j, i] = 1, -1
        basis.append(x)
    rows = []
    for y in (0, 1):
        x = diag(rotation, y * rotation, zeros(1))
        ad = Matrix(10, 10, lambda i, j: -((x * basis[j] - basis[j] * x) * basis[i]).trace() / 2)
        quartic, square = int((x**4).trace()), int((x**2).trace()) ** 2
        one = Fraction((ad**4).trace(), 48)
        three = sum(
            c * 5**n * (quartic if partition == (4,) else square) for (_, n, partition), c in tensor.items()
        )
        if one != Fraction(-quartic + square, 16) or three != Fraction(-square, 46080):
            raise ArithmeticError("The two SO(5) Cartan controls failed.")
        rows.append(
            {
                "two_block_coefficients": [1, y],
                "quartic_trace": quartic,
                "squared_trace": square,
                "T1": str(one),
                "T3": str(three),
            }
        )
    if (
        rows[0]["quartic_trace"] * rows[1]["squared_trace"]
        - rows[1]["quartic_trace"] * rows[0]["squared_trace"]
        != 16
    ):
        raise ArithmeticError("The SO(5) probe does not separate the two invariant quartics.")
    return rows


def build():
    graphs = json.loads((HERE.parent / "kernels_n3.json").read_text())
    rows, tensor = diagonal_three_loop(graphs)
    # Expand the two rank polynomials of REPORT section 3 for comparison.
    primitive = (160, -12, -9, 1)  # (N-8)(N-5)(N+4)
    square = (-36, 11, -1)
    expected = {("1", n, (4,)): Fraction(v, 829440) for n, v in enumerate(primitive)}
    expected.update({("1", n, (2, 2)): Fraction(v, 276480) for n, v in enumerate(square)})
    if tensor != expected:
        raise ArithmeticError(f"The orthogonal quartic tensor differs: {tensor}")
    data = json.loads((HERE / "kinematics.json").read_text())
    operators = [prepare_insertion(g, graph_colours) for g in data["rooted_graphs"]]
    return {
        "three_loop_graphs": rows,
        "T3": {str(k): str(v) for k, v in sorted(tensor.items())},
        "checks": compare(operators, polarize(tensor), data, skew_terms),
        "so5_factorization": rank_five_control(tensor),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(build(), indent=2) + "\n"
    path = HERE / "orthogonal.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise ArithmeticError("The orthogonal evidence changed.")
    print("Nine orthogonal graph colours and the complete rank-polynomial Ward identity checked.")
