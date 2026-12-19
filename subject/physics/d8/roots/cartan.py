"""Two-loop theta networks on commuting fields. All determinants are exact."""

from fractions import Fraction
from itertools import combinations
from operator import index


def determinant(rows):
    """Integer Bareiss elimination. Inputs are integer Cartan and wave data."""
    matrix = [list(map(index, row)) for row in rows]
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("expected a square matrix")
    if not n:
        return 1
    sign = previous = 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            sign *= -1
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        row = matrix[k]
        for i in range(k + 1, n):
            target = matrix[i]
            for j in range(k + 1, n):
                target[j], remainder = divmod(
                    row[k] * target[j] - target[k] * row[j], previous
                )
                assert not remainder
        previous = row[k]
    return sign * matrix[-1][-1]


def wave_determinant(first, second, momenta):
    """Two rows of charge evaluations, one momentum covector per field."""
    return determinant(
        [weight * component for weight in (u, v) for component in momentum]
        for u, v, momentum in zip(first, second, momenta, strict=True)
    )


def root_triples(roots, squared_lengths):
    """One unordered triple up to simultaneous negation, with its string factor."""
    roots = set(roots)
    if any(not any(root) for root in roots):
        raise ValueError("zero is not a root")
    for alpha, beta in combinations(sorted(roots), 2):
        gamma = tuple(-x - y for x, y in zip(alpha, beta, strict=True))
        if gamma not in roots or gamma <= beta or alpha >= tuple(-v for v in gamma):
            continue

        def length(step):
            k = 0
            while tuple(y + (k + 1) * step * x for x, y in zip(alpha, beta)) in roots:
                k += 1
            return k

        yield (
            (alpha, beta, gamma),
            (Fraction(squared_lengths[alpha], 2) * (length(-1) + 1) * length(1)),
        )


def root_sum(roots, squared_lengths, fields, momenta):
    """Return -omega_2/(pi N_2^(1)) in the conventions of the foundations text."""
    if not len(momenta):
        raise ValueError("missing momentum covectors")
    h = len(momenta[0])
    if h < 2 or h % 2 or len(fields) != 2 * h or len(momenta) != 2 * h:
        raise ValueError("ordinary CS needs positive even H and 2H fields")
    if any(len(p) != h for p in momenta) or any(map(sum, zip(*momenta))):
        raise ValueError("expected balanced wave covectors of length H")
    charges = {
        root: [sum(x * y for x, y in zip(root, field, strict=True)) for field in fields]
        for root in roots
    }
    return (-1) ** (h // 2) * sum(
        coefficient * wave_determinant(charges[alpha], charges[beta], momenta)
        for (alpha, beta, _), coefficient in root_triples(charges, squared_lengths)
    )


def plane_anomaly(x, y, dimension=4):
    """Type A eigenvalue plane, H=4 gives o'. The U(1) drops out."""
    if len(x) != len(y) or dimension < 2 or dimension % 2:
        raise ValueError("equal rank and positive even dimension required")
    return (-1) ** (dimension // 2) * sum(
        ((x[i] - x[k]) * (y[j] - y[k]) - (x[j] - x[k]) * (y[i] - y[k])) ** dimension
        for i, j, k in combinations(range(len(x)), 3)
    )
