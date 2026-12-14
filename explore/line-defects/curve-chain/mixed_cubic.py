"""Exact interpolation of the three-loop mixed curvature pole."""

import json
from hashlib import sha256
from collections import Counter
from math import comb, factorial, prod
from itertools import combinations, combinations_with_replacement, product
from flint import fmpz_mat, fmpz_mpoly_ctx

edges = [
    (1, 4),
    (0, 7),
    (0, 6),
    (2, 8),
    (2, 5),
    (2, 6),
    (3, 4),
    (3, 5),
    (3, 6),
    (7, 5),
    (8, 4),
]
C = fmpz_mat(
    [
        [-1, 0, 1, 1, 0, -1, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 1, -1, 0, -1, 1, 0, 0],
        [0, 1, -1, 0, -1, 1, 0, 0, 0, 1, 0],
        [0, 0, 0, 1, -1, 0, -1, 1, 0, 0, 1],
    ]
)
Ct = C.transpose()
# Paths from 0 to 2, 7, 8 respectively
paths = [[(2, 1), (5, -1)], [(1, 1)], [(2, 1), (3, 1), (5, -1)]]


def tensors():
    incidence = [[int(v == j) - int(u == j) for j in range(9)] for u, v in edges]
    assert (C * fmpz_mat(incidence)).tolist() == [[-1, 1] + [0] * 7] + [[0] * 9] * 3
    block = [
        [int(j == k) * r[i] for i in range(2, 9) for k in range(3)]
        + [int(j == 1) * r[1]]
        for r in incidence
        for j in range(3)
    ]
    tx = {}
    ty = {}
    tz = {}
    signs = []
    for X in combinations(range(11), 4):
        for Y in combinations([i for i in range(11) if i not in X], 3):
            Z = tuple(i for i in range(11) if i not in X + Y)
            omit = [3 * i + j for j, S in enumerate((X, Y, Z)) for i in S]
            sig = int(
                fmpz_mat([r for i, r in enumerate(block) if i not in omit]).det()
            ) * (-1) ** ((sum(omit) + 55) % 2)
            if sig:
                signs.append(
                    (
                        tx.setdefault(X, len(tx)),
                        ty.setdefault(Y, len(ty)),
                        tz.setdefault(Z, len(tz)),
                        sig,
                    )
                )
    return list(tx), list(ty), list(tz), signs


def at(t, data):
    tx, ty, tz, signs = data
    gram = C * fmpz_mat([[t[i] * int(z) for z in r] for i, r in enumerate(Ct.tolist())])
    u = int(gram.det())
    adj = gram.inv() * u
    adj = fmpz_mat([[int(x) for x in r] for r in adj.tolist()])
    w = [[int(x) for x in r] for r in (Ct * adj * C).tolist()]
    I = [int(r[0]) for r in (Ct * adj).tolist()]

    def source(p):
        j = [-sum(row[a] * t[a] * b for a, b in p) for row in w]
        for a, b in p:
            j[a] += u * b
        return j

    A, B, D = map(source, paths)
    X = [
        (A[i] * I[j] + I[i] * A[j]) * I[k] * I[l]
        + I[i] * I[j] * (A[k] * I[l] + I[k] * A[l])
        for i, j, k, l in tx
    ]
    Y = [
        A[i] * (B[j] * D[k] + D[j] * B[k])
        + A[j] * (B[i] * D[k] + D[i] * B[k])
        + A[k] * (B[i] * D[j] + D[i] * B[j])
        for i, j, k in ty
    ]
    Z = [w[i][j] * w[k][l] + w[i][k] * w[j][l] + w[i][l] * w[j][k] for i, j, k, l in tz]
    v = sum(X[i] * Y[j] * Z[k] * s for i, j, k, s in signs)
    out, r = divmod(v, u**6)
    assert not r
    return out


def main():
    data = tensors()

    values = {}
    for m in range(8):
        for coords in combinations_with_replacement(range(11), m):
            t = [1] * 11
            for i in coords:
                t[i] += 1
            values[coords] = at(t, data)

    p = fmpz_mpoly_ctx.get([f"t{i}" for i in range(11)])
    poly = p.constant(0)
    for coords in combinations_with_replacement(range(11), 7):
        nums = Counter(coords)
        den = prod(factorial(n) for n in nums.values())
        c = sum(
            (-1) ** (7 - j) * values[k]
            for j in range(8)
            for k in combinations(coords, j)
        )
        val, r = divmod(c, den)
        assert not r
        if val:
            poly += val * prod(p.gen(i) ** n for i, n in nums.items())
    z = p.gens()
    a, b, c, d, e, f, g, h = z[1] + z[9], z[2], z[3] + z[10], *z[4:9]

    def tree(first):
        inc = [[int(v == i) - int(u == i) for i in range(first, 9)] for u, v in edges]
        return sum(
            prod(z[i] for i in range(11) if i not in x)
            * int(fmpz_mat([inc[i] for i in x]).det()) ** 2
            for x in combinations(range(11), 9 - first)
        )

    U0 = tree(1)
    U = tree(2)
    assert U.gcd(U0) == 1
    assert U.derivative(0) == U0
    assert poly == c * U0 * ((a + b) * d * e + a * e * g + b * d * h + d * e * (g + h))
    assert len(values) == comb(18, 7)
    assert at(list(range(1, 12)), data) == 440667765
    assert all(x > 0 for x in poly.coeffs())
    print(
        json.dumps(
            dict(
                partitions=comb(11, 4) * comb(7, 3),
                nonzero_incidence=len(data[3]),
                interpolation_points=len(values),
                degree_7_positions=comb(17, 7),
                U0=len(U0),
                U=len(U),
                coefficients=Counter(map(int, poly.coeffs())),
                at_ones=values[()],
                at_1_to_11=440667765,
                sha256=sha256(str(sorted(poly.to_dict().items())).encode()).hexdigest(),
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
