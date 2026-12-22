"""Test the leading Laurent tensor in two.md. Requires numpy and python-flint."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial

import numpy as np
from flint import nmod_mat


def exponents(b):
    return [(i, j, b - i - j) for i in range(b + 1) for j in range(b - i + 1)]


def sectors():
    # (exterior degree, symmetric degree, output flag, common weight n,
    #  base weight, power of the shear; zero for no shear test)
    for a in range(4):
        for b in range(12):
            for c in (0, 1):
                for n in range(11):
                    if 3 * n - a - b + c < 0:
                        continue
                    for base in (-6, -8):
                        yield a, b, c, n, base, 0
                    if n >= 9:
                        yield a, b, c, n, -4, 0
                    if n in (8, 9):
                        yield a, b, c, n, -2, 3
                    if n == 9:
                        yield a, b, c, n, 2, 1
                    if n == 10:
                        yield a, b, c, n, 0, 1


def coordinates(a, b, c, n, base):
    rows = []
    columns = []
    weights = (-2, 0, 2)
    for I in combinations(range(3), a):
        for u in range(3) if c else [-1]:
            for v in exponents(b):
                j = tuple(n - int(i in I) - v[i] + int(i == u) for i in range(3))
                N = base + sum(weights[i] for i in I)
                N += sum(weights[i] * v[i] for i in range(3))
                if c:
                    N -= weights[u]
                for s in range(N // 6 + 1):
                    if (N - 6 * s) % 4 == 0:
                        columns.append((len(rows), (N - 6 * s) // 4, s))
                rows.append((I, u, v, j))
    index = {z[:3]: i for i, z in enumerate(rows)}
    return rows, columns, index


def determinant(matrix):
    if not matrix:
        return 1
    return sum(
        (-1) ** j * x * determinant([r[:j] + r[j + 1 :] for r in matrix[1:]])
        for j, x in enumerate(matrix[0])
    )


def symmetric_power(M, b, prime):
    # Column alpha is the polynomial product_i (sum_j M[ji] xi_j)^alpha_i.
    v = exponents(b)
    idx = {z: i for i, z in enumerate(v)}
    S = np.zeros((len(v), len(v)), dtype=np.int64)
    for j, alpha in enumerate(v):
        poly = {(0, 0, 0): 1}
        for i in range(3):
            for _ in range(alpha[i]):
                new = Counter()
                for k, val in poly.items():
                    for h in range(3):
                        r = list(k)
                        r[h] += 1
                        new[tuple(r)] += val * M[h][i]
                poly = {k: z % prime for k, z in new.items()}
        for k, val in poly.items():
            S[idx[k], j] = val
    return S


@lru_cache(maxsize=8)
def transform(a, b, c, t, prime):
    lambdas = (t, 1, -1 - t)
    V = [[pow(x, i, prime) for x in lambdas] for i in range(3)]
    M = [[int(x) for x in row] for row in nmod_mat(V, prime).inv().tolist()]
    sets = list(combinations(range(3), a))
    X = [
        [determinant([[M[i][j] for j in J] for i in I]) % prime for J in sets]
        for I in sets
    ]
    Y = np.array(V, dtype=np.int64).T if c else [[1]]
    S = symmetric_power(M, b, prime)
    return np.kron(np.kron(X, Y), S) % prime


def evaluate(a, b, c, rows, columns, t, prime):
    B, C = t * t + t + 1, t * (t + 1)
    M = transform(a, b, c, t, prime)
    monomials = [pow(B, i, prime) * pow(C, h, prime) % prime for _, i, h in columns]
    S = M[:, [z[0] for z in columns]] * np.array(monomials, dtype=np.int64) % prime
    # Residue of the test (n_1+n_2+n_3)^k is k! / product_i j_i!.
    # Then pull back the normal equations n_i = lambda_i z_i.
    scale = [
        factorial(j[0])
        * factorial(j[1])
        * factorial(j[2])
        * pow(t, -j[0], prime)
        * pow(-1 - t, -j[2], prime)
        % prime
        if min(j) >= 0
        else 0
        for _, _, _, j in rows
    ]
    return S, S * np.array(scale, dtype=np.int64)[:, None] % prime


def tensor_action(I, u, v, x, y):
    # Matrix unit E_xy on exterior and symmetric upper indices, dual on the output.
    if v[y]:
        w = list(v)
        w[x] += 1
        w[y] -= 1
        yield (I, u, tuple(w)), v[y]
    if u == x:
        yield (I, y, v), -1
    if y in I and (x == y or x not in I):
        J = list(I)
        J[J.index(y)] = x
        sign = (-1) ** sum(1 for i in I if min(x, y) < i < max(x, y))
        yield (tuple(sorted(J)), u, v), sign


def toric(rows, index, S, A, prime):
    equations = [S[i] for i, z in enumerate(rows) if min(z[3]) < 0]
    # Two independent traceless angular directions.
    for x in (0, 1):
        T = np.zeros_like(S)
        for i, z in enumerate(rows):
            if min(z[3]) < 0:
                continue
            for y in range(3):
                for m, sign in ((x, 1), (2, -1)):
                    for r, w in tensor_action(*z[:3], m, y):
                        j = index[r]
                        if min(rows[j][3]) >= 1:
                            T[j] += sign * w * A[i]
        equations.extend(T[i] % prime for i, z in enumerate(rows) if min(z[3]) >= 1)
    return equations


def shear(rows, index, A, q, prime):
    j1, j2, j3 = np.array([z[3] for z in rows]).T
    for s in range(q):
        T = A * (-1 - s - j1)[:, None]
        for i, z in enumerate(rows):
            for r, w in tensor_action(*z[:3], 0, 1):
                T[index[r]] -= 2 * w * A[i]
        A = T % prime
        A[(j1 + s + 1 < 0) | (j2 - 2 * (s + 1) < 0) | (j3 < 0), :] = 0
    return A


def rank(equations, prime):
    return nmod_mat(np.array(equations).tolist(), prime).rank() if equations else 0


def test(a, b, c, n, base, q, prime):
    rows, columns, index = coordinates(a, b, c, n, base)
    count = len(columns)
    if count == 0:
        return 0, 0, 0
    equations = []
    for t in (8, 10, 11, 14):
        S, A = evaluate(a, b, c, rows, columns, t, prime)
        equations.extend(toric(rows, index, S, A, prime))
        r = rank(equations, prime)
        if r == count:
            return count, count, count
    if q:
        _, A = evaluate(a, b, c, rows, columns, 2, prime)
        equations.extend(shear(rows, index, A, q, prime))
    return count, r, rank(equations, prime)


if __name__ == "__main__":
    print("prime base sectors columns toric joint shear_needed")
    for prime in (1009, 1013):
        totals = Counter()
        for sector in sectors():
            count, tor, joint = test(*sector, prime)
            if joint != count:
                raise ArithmeticError((prime, sector, count, tor, joint))
            base = sector[4]
            for i, value in enumerate((1, count, tor, joint, int(tor < count))):
                totals[base, i] += value
        for base in sorted({k[0] for k in totals}):
            print(prime, base, *(totals[base, i] for i in range(5)))
    # A top exterior mark and four two-forms, after removing the volume.
    print("quintuple prime n base sectors columns toric joint")
    for prime in (1009, 1013):
        for n, base, q in ((8, -4, 0), (9, 0, 1)):
            extra = [
                test(0, b, c, n, base, q, prime) for b in range(11) for c in (0, 1)
            ]
            sums = tuple(map(sum, zip(*extra)))
            if sums[0] != sums[2]:
                raise ArithmeticError((prime, n, base, sums))
            print("quintuple", prime, n, base, len(extra), *sums)
