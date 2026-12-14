"""Theta sign by polynomial cofactors and exact integration of each raw monomial."""

from functools import cache
from fractions import Fraction as Q
from math import factorial, prod
from flint import fmpz_mpoly_ctx, fmpz_mat
import json

E = [(0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)]
paths = [(0, 1, 2), (3, 4), (5, 6)]
where = [0, 0, 0, 1, 1, 2, 2]
F = [(-1, 0, -1), (1, 0, 0), (0, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)]
ctx = fmpz_mpoly_ctx.get(tuple("t" + str(j) for j in range(7)))
t = ctx.gens()
R = [sum(t[j] for j in path) for path in paths]
a, b, c = R
U = a * b + b * c + a * c
D = 2 * (t[1] - t[0]) * (t[4] - t[3]) * c


def currents():
    B = fmpz_mat([[int(i == v) - int(j == v) for v in range(5)] for i, j in E])
    L = B.transpose() * B
    S = B.transpose() * fmpz_mat(F)
    assert S == fmpz_mat([[L[i, 2], L[i, 4], int(i == 2)] for i in range(5)])
    assert S.rank() == 3
    v = [[sum(t[e] * F[e][h] for e in path) for h in range(3)] for path in paths]
    out = []
    for e, P in enumerate(where):
        for h in range(3):
            out.append(
                F[e][h] * U
                + sum(R[3 - P - Q] * (v[Q][h] - v[P][h]) for Q in range(3) if Q != P)
            )
    for h in range(3):
        V = [sum(t[e] * out[3 * e + h] for e in path) for path in paths]
        assert V[0] == V[1] == V[2]
        for i in range(5):
            assert (
                sum(int(B[e, i]) * out[3 * e + h] for e in range(7)) == int(S[i, h]) * U
            )
    return out


def determinant(P):
    C = [[int(p == i) - int(p == 2) for p in where] for i in (1, 0)]
    B = [[int(i == v) - int(j == v) for i, j in E] for v in range(5)]
    assert fmpz_mat(B + C).det() == 16
    V = [[P[3 * e + h] * r[e] for e in range(7)] for h in range(3) for r in C]

    @cache
    def minor(J):
        if not J:
            return ctx.constant(1)
        return sum(
            (-1) ** k * V[6 - len(J)][j] * minor(J[:k] + J[k + 1 :])
            for k, j in enumerate(J)
        )

    for j in range(7):
        assert (
            minor(tuple(i for i in range(7) if i != j)) == (-1) ** j * t[j] * U**4 * D
        )


@cache
def monomial(alpha, q):
    p = tuple(sum(alpha[i] + 1 for i in path) for path in paths)
    assert sum(p) == 2 * q and max(p) < q
    return Q(
        prod(factorial(x) for x in alpha) * prod(factorial(q - 1 - x) for x in p),
        factorial(q - 1) * prod(factorial(x - 1) for x in p),
    )


def value(P, q):
    return sum(int(z) * monomial(tuple(map(int, alpha)), q) for alpha, z in P.terms())


def main():
    P = currents()
    determinant(P)
    bare = value(D, 5)
    first = [value(D * u, 6) for u in P]
    second = [[value(D * u * v, 7) for v in P] for u in P]
    assert not bare and not any(first)
    M = [[-4, 14, -10], [2, -6, 4], [2, -8, 6]]
    A = [Q(1), Q(0), Q(1, 2)]
    for i, row in enumerate(second):
        p, h = where[i // 3], i % 3
        for j, w in enumerate(row):
            r, k = where[j // 3], j % 3
            assert (
                12960 * w == A[h] * int(k == 1) * M[p][r] + A[k] * int(h == 1) * M[r][p]
            )
    assert second[15][16] == Q(1, 2160)
    assert fmpz_mat([sum(M, []), sum(zip(*M), ())]).rank() == 2
    return dict(
        cofactors=7,
        monomials=monomial.cache_info().currsize,
        bare=str(bare),
        first=list(map(str, first)),
        second=[list(map(str, v)) for v in second],
        nonzero=sum(bool(x) for v in second for x in v),
        rank=fmpz_mat([[int(25920 * x) for x in v] for v in second]).rank(),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
