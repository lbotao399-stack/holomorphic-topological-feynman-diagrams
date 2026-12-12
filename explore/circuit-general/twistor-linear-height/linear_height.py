"""Cauchy--Hadamard coefficient certificates before expanding a current minor.

All original sources are retained.  The linear minor and its normalization
are exactly those of current_minor.numerator; no value at a sample point is
used to choose the normalization or the coefficient bound.
"""
from fractions import Fraction
from hashlib import sha256
from math import factorial, isqrt, lcm, prod
from pathlib import Path
from types import SimpleNamespace
import json
import sys

from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "series-fibres"),
               str(ROOT / "explore/nonSP/verify/k4_periods")]
from core_numerator import _integer_sources
from reciprocal import _simplex_denominator
import current_minor


def linear_minor(reduction):
    """Return the integer-scaled reduction, minor, exact prefactor and source scale."""
    reduction, source_factor = _integer_sources(reduction)
    n, h, edges = reduction.n, reduction.H, reduction.G.ne
    if n < 2:
        raise ValueError("This linear-minor certificate requires at least two loops.")
    flow = [[int(value) for value in row] for row in reduction.y0]
    extended = [list(column) + row for column, row in zip(zip(*reduction.C), flow)]
    dimension = n * (n + h)

    def slot(row, column):
        return n * row + column if column < n else n * n + (column - n) * n + row

    columns = [[0] * dimension for _ in range(edges)]
    for edge, vector in enumerate(extended):
        for row in range(n):
            for column, value in enumerate(vector):
                columns[edge][slot(row, column)] = vector[row] * value
    echelon, rank = fmpq_mat(columns).rref()
    if rank != edges:
        return reduction, None, Fraction(0), source_factor
    pivots = [next(j for j in range(dimension) if echelon[i, j]) for i in range(edges)]
    complement = [j for j in range(dimension) if j not in pivots]
    denominator = prod(lcm(*(int(echelon[i, j].q) for i in range(edges)))
                       for j in complement)
    determinant = int(fmpz_mat([[row[j] for j in pivots] for row in columns]).det())
    sign = (-1) ** (sum(j - i for i, j in enumerate(pivots)) + (n * n - 1) * edges)
    prefactor = Fraction(sign * determinant, denominator)
    captured = []

    def retain_matrix(matrix, context):
        captured.append(matrix)
        return context.constant(0)

    # This callback retains the linear matrix without expanding its determinant.
    # The zero returned to the constructor is discarded, not a claimed numerator.
    current_minor.numerator(SimpleNamespace(n=n, N=edges, C=reduction.C),
                            reduction.full_sources, flow, determinant=retain_matrix)
    if len(captured) != 1 or len(captured[0]) != n * n - 1:
        raise ArithmeticError("The current minor did not have its prescribed dimension.")
    return reduction, captured[0], prefactor, source_factor


def coefficient_certificate(reduction):
    """Bound every coefficient of denominator times the reciprocal core polynomial."""
    scaled, matrix, prefactor, source_factor = linear_minor(reduction)
    moment_denominator = prod(_simplex_denominator(chain.length - 1, scaled.n - 1, 100000)
                              for chain in scaled.chains)
    volume_denominator = prod(factorial(chain.length - 1) for chain in scaled.chains)
    bounds, coefficients = [], []
    for row in matrix or ():
        row_bounds, row_coefficients = [], []
        for entry in row:
            values = [0] * scaled.G.ne
            for powers, value in entry.terms():
                if sum(powers) != 1:
                    raise ArithmeticError("The retained current minor is not homogeneous linear.")
                edge = next(i for i, power in enumerate(powers) if power)
                values[edge] = int(value)
            row_coefficients.append(values)
            # On t_e = R_c x_e, |R_c|=1 and sum_{e in c}x_e=1.
            row_bounds.append(sum(max(abs(values[e]) for e in chain.edges)
                                  for chain in scaled.chains))
        bounds.append(row_bounds)
        coefficients.append(row_coefficients)
    row_squares = [sum(value * value for value in row) for row in bounds]
    column_squares = [sum(value * value for value in column) for column in zip(*bounds)]
    squared = min(prod(row_squares), prod(column_squares)) if matrix else 0
    numerator = squared * (moment_denominator * abs(prefactor.numerator)) ** 2
    denominator = (volume_denominator * prefactor.denominator) ** 2
    bound = isqrt(numerator // denominator)
    if bound * bound * denominator < numerator:
        bound += 1
    certificate = {
        "method": "linear current minor; simplex-aware Hadamard; multivariate Cauchy",
        "original_edges": list(map(list, scaled.G.edges)),
        "scaled_integer_sources": [[int(x) for x in row] for row in scaled.full_sources],
        "chain_lengths": [chain.length for chain in scaled.chains],
        "matrix_dimension": scaled.n * scaled.n - 1,
        "constant_columns_independent": matrix is not None,
        "linear_minor_prefactor": str(prefactor),
        "linear_minor_coefficients_sha256": sha256(json.dumps(coefficients,
                separators=(",", ":")).encode()).hexdigest(),
        "entry_modulus_bounds": bounds,
        "row_norm_squares": row_squares,
        "column_norm_squares": column_squares,
        "hadamard_squared": str(squared),
        "simplex_volume_denominator": volume_denominator,
        "moment_denominator": moment_denominator,
        "source_scaling_factor": source_factor,
        "denominator": moment_denominator * source_factor,
        "coefficient_bound": str(bound),
        "coefficient_bound_bits": bound.bit_length(),
        "crt_modulus_must_exceed": str(2 * bound),
    }
    return certificate


def check_density(reduction, points):
    """Independent grounded-Laplacian check of the algebraically fixed prefactor."""
    from htk import brute
    scaled, matrix, prefactor, source_factor = linear_minor(reduction)
    result = []
    for point in points:
        point = list(map(int, point))
        original = brute.density(reduction.G, point, reduction.full_sources).rational()
        original *= brute.symanzik_U(reduction.G, point) ** (reduction.n + reduction.H)
        observed = (prefactor * int(fmpz_mat([[int(entry(*point)) for entry in row]
                                             for row in matrix]).det()) / source_factor
                    if matrix else Fraction(0))
        if original != observed:
            raise ArithmeticError("The linear minor disagrees with the original current determinant.")
        result.append({"resistances": point, "complete_numerator": str(original)})
    return result
