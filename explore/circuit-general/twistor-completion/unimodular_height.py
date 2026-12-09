"""Exact coefficient bounds after verified integer changes of row and column basis."""
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial, isqrt, prod
from pathlib import Path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "twistor-linear-height"))
from linear_height import linear_minor, coefficient_certificate as original_certificate


def coefficients(reduction):
    scaled, matrix, prefactor, source_factor = linear_minor(reduction)
    if matrix is None:
        return scaled, None, prefactor, source_factor
    size = len(matrix)
    output = [[[0]*scaled.G.ne for _ in range(size)] for _ in range(size)]
    for i, row in enumerate(matrix):
        for j, entry in enumerate(row):
            for powers, value in entry.terms():
                if sum(powers) != 1:
                    raise ArithmeticError("The original minor is not homogeneous linear.")
                edge = next(k for k, power in enumerate(powers) if power)
                output[i][j][edge] = int(value)
    return scaled, output, prefactor, source_factor


def modulus_certificate(reduction, values, prefactor, moment_denominator):
    bounds = [[sum(max(abs(entry[e]) for e in chain.edges) for chain in reduction.chains)
               for entry in row] for row in values]
    row_squares = [sum(value*value for value in row) for row in bounds]
    column_squares = [sum(value*value for value in column) for column in zip(*bounds)]
    squared = min(prod(row_squares), prod(column_squares))
    volume = prod(factorial(chain.length-1) for chain in reduction.chains)
    numerator = squared*(moment_denominator*abs(prefactor.numerator))**2
    denominator = (volume*prefactor.denominator)**2
    bound = isqrt(numerator//denominator)
    bound += int(bound*bound*denominator < numerator)
    return {"entry_modulus_bounds":bounds, "row_norm_squares":row_squares,
            "column_norm_squares":column_squares,"hadamard_squared":str(squared),
            "coefficient_bound":str(bound),"coefficient_bound_bits":bound.bit_length(),
            "crt_modulus_must_exceed":str(2*bound),
            "linear_minor_coefficients_sha256":sha256(json.dumps(values,separators=(",", ":")).encode()).hexdigest()}


def _list(matrix):
    return [[int(matrix[i,j]) for j in range(matrix.ncols())] for i in range(matrix.nrows())]


def _apply(values, left, right):
    size, edges = len(values), len(values[0][0])
    result = [[[0]*edges for _ in range(size)] for _ in range(size)]
    for edge in range(edges):
        matrix = fmpz_mat([[values[i][j][edge] for j in range(size)] for i in range(size)])
        matrix = left*matrix*right
        for i in range(size):
            for j in range(size):
                result[i][j][edge] = int(matrix[i,j])
    return result


def coefficient_certificate(reduction):
    base = original_certificate(reduction)
    scaled, values, prefactor, _ = coefficients(reduction)
    if values is None:
        return base
    original = values
    size, edges = len(values), scaled.G.ne
    identity = fmpz_mat([[int(i==j) for j in range(size)] for i in range(size)])
    left, right = identity, identity
    best_left, best_right = left, right
    best_values = values
    best_bound = int(base["coefficient_bound"])
    candidates = [best_bound.bit_length()]
    for step in range(4):
        work = [[values[j][i] for j in range(size)] for i in range(size)] if step%2 else values
        flattened = fmpz_mat([[value for entry in row for value in entry] for row in work])
        reduced, transform = flattened.lll(transform=True)
        if abs(int(transform.det())) != 1 or transform*flattened != reduced:
            raise ArithmeticError("The proposed integer basis transformation is not unimodular.")
        work = [[[int(reduced[i,j*edges+e]) for e in range(edges)]
                 for j in range(size)] for i in range(size)]
        if step%2:
            values = [[work[j][i] for j in range(size)] for i in range(size)]
            right = right*transform.transpose()
        else:
            values = work
            left = transform*left
        proof = modulus_certificate(scaled,values,prefactor,base["moment_denominator"])
        bound = int(proof["coefficient_bound"])
        candidates.append(bound.bit_length())
        if bound < best_bound:
            best_bound = bound
            best_left, best_right, best_values = left, right, values
    if _apply(original,best_left,best_right) != best_values:
        raise ArithmeticError("The entire transformed linear minor differs coefficientwise.")
    sign = int(best_left.det())*int(best_right.det())
    result = {**base, **modulus_certificate(scaled,best_values,prefactor,base["moment_denominator"]),
              "method":"linear current minor; exact unimodular row and column bases; simplex-aware Hadamard; multivariate Cauchy",
              "original_linear_minor_coefficients_sha256":base["linear_minor_coefficients_sha256"],
              "original_linear_minor_prefactor":base["linear_minor_prefactor"],
              "linear_minor_prefactor":str(sign*prefactor),
              "original_coefficient_bound":base["coefficient_bound"],
              "left_integer_basis":_list(best_left),"right_integer_basis":_list(best_right),
              "left_basis_determinant":int(best_left.det()),
              "right_basis_determinant":int(best_right.det()),
              "candidate_bound_bits":candidates}
    return result


def verify_certificate(reduction, certificate):
    if "joint_fraction_certificate" in certificate:
        from joint_denominator import verify_certificate as verify_joint
        verify_joint(reduction, certificate, verify_certificate)
        return
    base = original_certificate(reduction)
    if "left_integer_basis" not in certificate:
        if certificate != base:
            raise ArithmeticError("An original coefficient certificate changed.")
        return
    scaled, values, prefactor, _ = coefficients(reduction)
    left, right = fmpz_mat(certificate["left_integer_basis"]), fmpz_mat(certificate["right_integer_basis"])
    size = len(values)
    if any(matrix.nrows()!=size or matrix.ncols()!=size or abs(int(matrix.det()))!=1
           for matrix in (left,right)):
        raise ArithmeticError("Invalid integer row or column basis.")
    transformed = _apply(values,left,right)
    proof = modulus_certificate(scaled,transformed,prefactor,base["moment_denominator"])
    if any(certificate[key]!=value for key,value in proof.items()):
        raise ArithmeticError("The exact transformed coefficient bound differs.")
    expected = {"original_linear_minor_coefficients_sha256":base["linear_minor_coefficients_sha256"],
                "original_linear_minor_prefactor":base["linear_minor_prefactor"],
                "linear_minor_prefactor":str(int(left.det())*int(right.det())*prefactor),
                "original_coefficient_bound":base["coefficient_bound"],
                "left_basis_determinant":int(left.det()),"right_basis_determinant":int(right.det())}
    if any(certificate[key]!=value for key,value in expected.items()):
        raise ArithmeticError("A source, normalization or determinant-sign identity failed.")
    changed = set(proof) | set(expected) | {"method","left_integer_basis","right_integer_basis","candidate_bound_bits"}
    if any(certificate[key]!=value for key,value in base.items() if key not in changed):
        raise ArithmeticError("An original source or denominator was changed.")
    if int(certificate["coefficient_bound"]) > int(base["coefficient_bound"]):
        raise ArithmeticError("The selected bound became larger than the original bound.")
