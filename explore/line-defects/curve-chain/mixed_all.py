"""Mixed two-loop substitution by incidence, real pairing, and beta moments."""

import json
from hashlib import sha256
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial as fac, prod, comb
from flint import fmpz_mpoly_ctx, fmpz_mat

edges = [(0, 4), (0, 3), (2, 1), (3, 5), (2, 3), (4, 2), (5, 1)]
D = [[int(v == i) - int(u == i) for i in range(6)] for u, v in edges]


def polynomial_check():
    # A path and two cycles, in oriented edge order
    C = [[1, 0, 1, 0, 0, 1, 0], [1, -1, 0, 0, 1, 1, 0], [0, 0, 1, -1, -1, 0, -1]]
    assert (fmpz_mat(C) * fmpz_mat(D)).tolist() == [
        [-1, 1, 0, 0, 0, 0],
        [0] * 6,
        [0] * 6,
    ]
    Q = fmpz_mpoly_ctx.get([f"t{i}" for i in range(7)])
    t = Q.gens()
    G = [
        [sum(C[i][k] * C[j][k] * t[k] for k in range(7)) for j in range(3)]
        for i in range(3)
    ]

    def adj(i, j):
        a, b = [r for r in range(3) if r != j]
        c, d = [r for r in range(3) if r != i]
        return (-1) ** (i + j) * (G[a][c] * G[b][d] - G[a][d] * G[b][c])

    def tree(start):
        return sum(
            prod(t[j] for j in range(7) if j not in X)
            * int(fmpz_mat([D[i][start:] for i in X]).det()) ** 2
            for X in combinations(range(7), 6 - start)
        )

    U = tree(2)
    U0 = tree(1)
    assert U == sum(G[0][i] * adj(i, 0) for i in range(3))
    a, b, c = t[0] + t[5] + t[1], t[2] + t[6] + t[3], t[4]
    assert U0 == a * b + b * c + c * a
    P = [
        [
            sum(C[j][i] * C[k][l] * adj(j, k) for j in range(3) for k in range(3))
            for l in range(7)
        ]
        for i in range(7)
    ]
    I = [sum(P[i][j] * D[j][1] for j in range(7)) for i in range(7)]
    assert I[0] == (b + c) * t[1] + c * (t[3] + t[6])

    def source(path):
        return [
            int(i in path) * U - sum(P[i][j] * t[j] for j in path) for i in range(7)
        ]

    A = source([0])
    B = source([1, 3])
    block = [
        [int(j == k) * r[i] for i in range(2, 6) for k in range(3)]
        + [int(j == k) * r[1] for k in (1, 2)]
        for r in D
        for j in range(3)
    ]
    total = 0
    counts = Counter()
    for X in combinations(range(7), 3):
        for Y in combinations([i for i in range(7) if i not in X], 2):
            Z = tuple(i for i in range(7) if i not in X + Y)
            omit = [3 * i + j for j, S in enumerate((X, Y, Z)) for i in S]
            sig = int(
                fmpz_mat([r for i, r in enumerate(block) if i not in omit]).det()
            ) * (-1) ** ((sum(omit) + 21) % 2)
            counts[str(sig)] += 1
            if sig:
                i, j = Y
                k, l = Z
                total -= (
                    sig * prod(I[x] for x in X) * (A[i] * B[j] + B[i] * A[j]) * P[k][l]
                )
    assert total == U**4 * U0
    return dict(
        incidence_minors=counts,
        U_terms=len(U),
        tree_terms=len(U0),
        cleared_terms=len(total),
        sum_coefficients=int(sum(total.coeffs())),
        sha256=sha256(str(sorted(total.to_dict().items())).encode()).hexdigest(),
    )


def rising(a, n):
    return prod(a + i for i in range(n))


def moment(k):
    return (
        F(fac(k), 1)
        / rising(F(7, 2), k)
        * (F(8, 3) - (4 - F(4, 3 * (k + 2))) * rising(F(1, 2), k + 1) / fac(k + 1))
    )


def direct(k):
    return sum(
        F(comb(k, i) * 4, (k - i + 1) * (k - i + 2) * (i + 2))
        * rising(F(1, 2), i)
        * rising(3, k - i)
        / rising(F(7, 2), k)
        for i in range(k + 1)
    )


def coefficients(s, k):
    K = k + 2 * s
    W = prod(moment(k + 2 * i) for i in range(s)) * F(1, 80**s)
    C = F(1, 8) * rising(F(3, 2), K) / rising(3, K)
    return [
        str(W * (-1) ** K * fac(K + 1) * C / 4),
        str(W * (-1) ** (K + 1) * fac(K) * C / 6),
    ]


def main():
    assert all(moment(k) == direct(k) > 0 for k in range(41))
    assert coefficients(1, 0) == ["3/4096", "-1/6144"]
    print(
        json.dumps(
            dict(
                polynomial=polynomial_check(),
                moments=[str(moment(k)) for k in range(41)],
                coefficients_in_units_of_pi_to_minus_4_times_s_plus_1=[
                    dict(s=s, k=k, relative_common=coefficients(s, k))
                    for s in range(5)
                    for k in range(4)
                ],
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
