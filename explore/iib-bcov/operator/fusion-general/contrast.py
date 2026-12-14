"""Independent coefficient and rank checks for the rank-three scalar measurement."""

from itertools import permutations, combinations
from fractions import Fraction
from math import factorial
from flint import fmpz_mat
import json
import sympy as S
from top import edges, orbits


def symmetries():
    # On R^5/<1> the first four basis vectors are independent, the fifth is minus their sum.
    v = [[int(i == j) for i in range(4)] for j in range(4)] + [[-1] * 4]
    pairs = list(combinations(range(4), 2))
    matrices = []
    for perm in permutations(range(5)):
        columns = [v[k] for k in perm[:4]]
        matrices.append(
            [
                columns[i][a] * columns[j][b] - columns[j][a] * columns[i][b]
                for a, b in pairs
                for i, j in pairs
            ]
        )
    rows = fmpz_mat(matrices)
    assert rows.rank() == 36
    return rows.nrows(), rows.ncols(), rows.rank()


def rank_readings():
    # Evaluate all elementary symmetric polynomials of the four Gram eigenvalues.
    # By conjugating with the five-label metric they are symmetric in hard labels.
    I = S.eye(4)
    W = I - S.ones(4, 4) / 5
    t = S.Symbol("t")
    values = {}
    for r in range(5):
        A = S.diag(*[int(i < r) for i in range(4)])
        coeff = S.Poly((I + t * W * A).det(), t)
        assert coeff.degree() == r
        values[r] = [str(coeff.nth(i)) for i in range(5)]
    return values


def four():
    u = list(S.symbols("u:4")) + [0]
    v = list(S.symbols("v:4")) + [0]
    t = S.Symbol("t")
    a = [u[i] - u[j] for i, j in edges]
    b = [v[i] - v[j] for i, j in edges]
    J = S.eye(4) - S.ones(4) / 5
    x = S.Matrix(u[:4])
    y = S.Matrix(v[:4])

    def pair(x, y):
        return (x.T * J * y)[0]

    area = pair(x, x) * pair(y, y) - pair(x, y) ** 2
    substitution = dict(zip(u[:4] + v[:4], [1, 0, 0, 0, 0, 1, 0, 0]))
    assert area.subs(substitution) == S.Rational(3, 5)
    records = []
    for orbit in orbits(2).values():
        pair_sum = S.Integer(0)
        diag = S.Integer(0)
        for i, j in orbit:
            pair_sum += (a[i] ** 2 * b[j] ** 2 + b[i] ** 2 * a[j] ** 2) / 2
            diag += (a[i] + t * b[i]) ** 2 * (a[j] + t * b[j]) ** 2
        coeff = S.expand(diag).coeff(t, 2)
        c = (6 * pair_sum - coeff).subs(substitution)
        assert S.expand(6 * pair_sum - coeff - 5 * c * area / 3) == 0
        records.append(
            [str(x) for x in [pair_sum.subs(substitution), coeff.subs(substitution), c]]
        )
    assert records == [["1", "6", "0"], ["9/2", "9", "18"], ["3", "6", "12"]], records
    return records


def gap():
    # Complex rank-two quotient, unit coframe for the first column map.
    a, b, c, d = S.symbols("a b c d", real=True)
    x, y, z, w = S.symbols("x y z w", real=True)
    r, s, t, u = S.symbols("r s t u", real=True)
    X = S.Matrix([[1, 0, 0], [0, 1, 0]])
    Y = S.Matrix(
        [
            [a + S.I * x, b + S.I * y, r + S.I * s],
            [c + S.I * z, d + S.I * w, t + S.I * u],
        ]
    )

    def mixed(A, B):
        return S.expand(
            sum(
                S.expand_complex(
                    A[:, i].row_join(B[:, j]).det()
                    * S.conjugate(A[:, i].row_join(B[:, j]).det())
                )
                for i in range(A.cols)
                for j in range(B.cols)
            )
        )

    T = S.Symbol("T", real=True)
    H = Y[:, :2]
    R = (H + H.H) / 2
    K = H - R

    def square(X):
        return S.trace(X * X.H)

    value = S.expand(6 * mixed(X, Y) - mixed(X + T * Y, X + T * Y).coeff(T, 2))
    assert (
        S.expand(
            value
            - 4
            * (square(Y[:, 2]) + square(K) + 2 * square(R - S.trace(R) * S.eye(2) / 2))
        )
        == 0
    )
    hess = S.hessian(value, [a, b, c, d, x, y, z, w, r, s, t, u])
    assert hess.rank() == 11
    return dict(normalized_hessian_rank=hess.rank(), polynomial=str(value))


def run():
    assert Fraction(factorial(2), factorial(6)) == Fraction(1, 360)
    return dict(
        orbit_span=symmetries(),
        rank_determinants=rank_readings(),
        four=four(),
        gap=gap(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
