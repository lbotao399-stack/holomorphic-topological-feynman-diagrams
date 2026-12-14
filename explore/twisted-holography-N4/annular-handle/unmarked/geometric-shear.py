"""Universal superconnection test and reconstruction of labeled derivations."""

from itertools import permutations
import json
from flint import fmpz_mat as Mat, fmpq_mat


def exterior_checks(maximum):
    # Exterior algebra on three odd coordinates, with an independent
    # two-even two-odd matrix factor. Use ordinary multiplication of
    # graded block matrices: odd elements anticommute across factors.
    dim = 32

    def build(fn):
        return Mat(
            [[fn(i // 4, i % 4, j // 4, j % 4) for j in range(dim)] for i in range(dim)]
        )

    E = []
    for k in range(3):
        bit = 1 << k
        E.append(
            build(
                lambda a, i, b, j: int(i == j and not b & bit and a == b | bit)
                * (-1) ** ((b & (bit - 1)).bit_count())
            )
        )
    T = [a.transpose() for a in E]
    I = Mat([[int(i == j) for j in range(dim)] for i in range(dim)])
    zero = 0 * I
    C = zero
    w = (2, 3, 5)
    K = sum((x * M for x, M in zip(w, T)), zero)
    for mask in range(8):
        parity = (mask.bit_count() + 1) % 2

        def fn(a, i, b, j):
            return (
                int(a == b and (i // 2 + j // 2) % 2 == parity)
                * (-1) ** (parity * b.bit_count())
                * ((3 * i + 7 * j + mask**2 + 5 * mask * j + 1) % 11 - 5)
            )

        piece = build(fn)
        for j in range(2, -1, -1):
            if mask & (1 << j):
                piece = T[j] * piece
        C = C + piece
    assert K * C + C * K == zero
    if C * C == zero:
        raise AssertionError
    D = K + C
    rows = []
    for i, j in permutations(range(3), 2):
        P = E[j] * C + C * E[j]
        QP = C * C * E[j] - E[j] * C * C
        assert D * P - P * D == QP
        S = I
        QS = zero
        power = I
        signed = []
        for d in range(1, maximum + 1):
            eps = (-1) ** d
            W = eps * E[j] * T[i] * S
            QW = eps * E[j] * T[i] * QS
            power = power * P
            result = eps * w[j] ** d * T[i] + W * D - D * W + QW
            assert result == T[i] * power
            assert W * W == W * result == result * W == zero
            signed.append(
                int(
                    sum(
                        (1 + r * dim + c) * result[r, c]
                        for r in range(dim)
                        for c in range(dim)
                    )
                )
            )
            QS = -QP * S - P * QS
            S = w[j] ** d * I - P * S
        rows.append(dict(target=i + 1, source=j + 1, coefficients=signed))
    return rows


def moments(n):
    # Three independent charts. In addition to three scalar coordinates,
    # follow two independent columns of n odd coefficients.
    scalar = [
        [(k + 1) * j ** (k + 1) + k + 3 * j + 1 for j in range(n)] for k in range(3)
    ]
    basis = [[int(i == j) for j in range(n)] for i in range(n)]
    data = scalar + basis + basis
    # Generic labeled variations check all reconstruction slots.
    variations = [
        [2 + j * j - 3 * k + j * k for j in range(n)] for k in range(len(data))
    ]
    checks = []
    for axis in range(3):
        z = scalar[axis]
        V = Mat([[a**p for a in z] for p in range(n)])
        inv = fmpq_mat(V).inv()

        def solve(values):
            m = inv * fmpq_mat([[x] for x in values])
            return [m[i, 0] for i in range(n)]

        # d sum z^j / j for j=1...n
        dz = solve(
            [sum(x**p * v for x, v in zip(z, variations[axis])) for p in range(n)]
        )
        assert dz == variations[axis]
        for val, dval in zip(data, variations):
            moments = [
                sum(
                    x**p * dv + (p * x ** (p - 1) * dx * t if p else 0)
                    for x, dx, t, dv in zip(z, variations[axis], val, dval)
                )
                for p in range(n)
            ]
            stripped = [
                moments[p]
                - (
                    sum(p * x ** (p - 1) * dx * t for x, dx, t in zip(z, dz, val))
                    if p
                    else 0
                )
                for p in range(n)
            ]
            assert solve(stripped) == dval
        checks.append(str(V.det()))
    return dict(N=n, determinants=checks, entries=3 * n * (len(data) + 1))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                koszul=exterior_checks(10), moments=[moments(n) for n in range(1, 13)]
            ),
            indent=2,
        )
    )
