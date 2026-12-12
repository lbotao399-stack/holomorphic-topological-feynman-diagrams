"""Independent field-linear-algebra controls for complete-support interpolation."""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "explore/circuit-general/twistor-completion/geometric_interpolation.py"
sys.path.insert(0, str(SOURCE.parent))
from geometric_interpolation import RemainderTree, interpolation_kernel


def solve(matrix, values, prime):
    """Literal integer Gauss elimination; no FLINT polynomial arithmetic."""
    size = len(values)
    rows = [[value % prime for value in row] + [rhs % prime]
            for row, rhs in zip(matrix, values, strict=True)]
    for column in range(size):
        pivot = next(row for row in range(column, size) if rows[row][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        inverse = pow(rows[column][column], -1, prime)
        rows[column] = [value * inverse % prime for value in rows[column]]
        for row in range(size):
            if row == column:
                continue
            factor = rows[row][column]
            rows[row] = [(left - factor * right) % prime
                         for left, right in zip(rows[row], rows[column], strict=True)]
    assert all(rows[i][j] == int(i == j) for i in range(size) for j in range(size))
    return [row[-1] for row in rows]


def run():
    checks = []
    total_coefficients = 0
    total_sample_points = 0
    total_monomial_values = 0
    for prime in (101, 1009, 65537):
        for dimensions in (1, 2, 3):
            exponents = sorted(
                (powers for powers in product(range(3), repeat=dimensions) if sum(powers) <= 3),
                key=lambda powers: sum(value * 3**axis for axis, value in enumerate(powers)))
            codes = tuple(sum(value * 3**axis for axis, value in enumerate(powers)) for powers in exponents)
            kernel = interpolation_kernel(prime, codes, dimensions, 3)
            size = len(codes)
            direct_matrix = []
            for point in kernel["points"]:
                row = []
                for powers in exponents:
                    value = 1
                    for coordinate, exponent in zip(point, powers, strict=True):
                        value = value * pow(int(coordinate), exponent, prime) % prime
                    row.append(value)
                direct_matrix.append(row)
            assert direct_matrix == [[pow(root, position, prime) for root in kernel["roots"]]
                                     for position in range(size)]
            total_monomial_values += size * size
            vectors = [[int(position == basis) for position in range(size)] for basis in range(size)]
            vectors += [[(17 * position * position - 11 * position + 7) % prime for position in range(size)],
                        [0] * size]
            tree = kernel["tree"]
            for coefficients in vectors:
                samples = [sum(value * coefficient for value, coefficient in zip(row, coefficients, strict=True)) % prime
                           for row in direct_matrix]
                independent = solve(direct_matrix, samples, prime)
                assert independent == coefficients
                series = tree.context(samples)
                numerator = tree.product.reverse(degree=size).mul_low(series, size).reverse(degree=size - 1)
                recovered = [int(value) * inverse % prime for value, inverse in
                             zip(tree.evaluate(numerator), kernel["inverse_derivative"], strict=True)]
                assert recovered == independent
                total_coefficients += size
                total_sample_points += size
            checks.append({"prime": prime, "dimensions": dimensions, "complete_support_size": size,
                           "full_basis_vectors_and_controls": len(vectors), "all_equal": True})
    rejected = []
    for name, arguments in (
            ("duplicate support codes", (101, (0, 0), 1, 3)),
            ("primitive-root order alias", (101, (0, 100), 1, 3)),
            ("negative exponent", (101, (-1, 1), 1, 3)),
            ("composite modulus", (91, (0, 1), 1, 3)),
            ("empty support", (101, (), 1, 3))):
        try:
            interpolation_kernel(*arguments)
        except ValueError:
            rejected.append(name)
        else:
            raise AssertionError(name)
    try:
        RemainderTree([1, 1], 101)
    except ArithmeticError:
        rejected.append("duplicate interpolation nodes")
    else:
        raise AssertionError("duplicate interpolation nodes")
    return {
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "controls": checks,
        "coefficient_comparisons_with_independent_gauss_elimination": total_coefficients,
        "independent_multivariate_monomial_values": total_monomial_values,
        "complete_multivariate_polynomial_samples": total_sample_points,
        "rejected_invalid_inputs": rejected,
        "scope": "complete finite polynomial spaces and exact linear algebra; physical graph control is separate",
        "all_checks_passed": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    output = Path(__file__).with_name("2026-12-12-geometric-interpolation-review.json")
    if args.write:
        output.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(output.read_text()) == result
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
