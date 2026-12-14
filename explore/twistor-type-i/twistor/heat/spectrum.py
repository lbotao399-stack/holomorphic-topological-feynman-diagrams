"""Exact compact Casimir, first isotype and global polygon checks."""

from fractions import Fraction
from itertools import combinations, product
import json

from sympy import Matrix, Rational, eye, kronecker_product, trace, zeros

I = range(3)
P = range(4)
IDX = list(product(I, repeat=2))


def wedge(n, p, i, j):
    """Matrix units acting by derivations on an exterior power."""
    basis = list(combinations(range(n), p))
    mat = zeros(len(basis))
    for k, word in enumerate(basis):
        if j not in word:
            continue
        others = tuple(a for a in word if a != j)
        if i in others:
            continue
        target = tuple(sorted((i,) + others))
        mat[basis.index(target), k] = (-1) ** (word.index(j) + target.index(i))
    return mat


def casimir(p, q, spin=False):
    A = {}
    C = {}
    for i, j in IDX:
        A[i, j] = kronecker_product(eye(wedge(3, p, i, j).rows), wedge(3, q, i, j))
        C[i, j] = kronecker_product(wedge(3, p, i, j), eye(wedge(3, q, i, j).rows))
    n = A[0, 0].rows
    rep = {
        (i, j): A[i, j] - C[j, i] + (q - p - 2 * int(spin)) * int(i == j) * eye(n)
        for i, j in IDX
    }
    tr = sum((rep[i, i] for i in I), zeros(n))
    K = sum((rep[i, j] * rep[j, i] for i, j in IDX), zeros(n)) - tr * tr / 4
    extra = 2 * sum((A[i, j] * rep[j, i] for i, j in IDX), zeros(n)) - tr - K
    assert extra == 3 * int(spin) * eye(n)
    return rep


def low():
    for p, q in product(P, repeat=2):
        casimir(p, q)
    open_rep = [casimir(0, q, True) for q in P]
    # Restrict the exterior square to d x U, d=det(U)^-1.
    for i, j in IDX:
        op = wedge(4, 2, i + 1, j + 1) - int(i == j) * wedge(4, 2, 0, 0)
        assert op == Matrix.diag(open_rep[1][i, j], open_rep[2][i, j])
    central = [4 * q - 6 for q in P]
    assert central == [-6, -2, 2, 6]
    # Dominant labels with a+b+c>=3 have Casimir at least 9.
    rates = []
    for a, b, c in product(range(3), repeat=3):
        if a + b + c >= 3 or (a + 2 * b + 3 * c) % 4 != 2:
            continue
        q = (
            3 * a * a
            + 4 * b * b
            + 3 * c * c
            + 4 * a * b
            + 2 * a * c
            + 4 * b * c
            + 12 * a
            + 16 * b
            + 12 * c
        )
        assert q % 4 == 0
        rates.append([a, b, c, q // 4 + 3])
    assert min(r[-1] for r in rates) == 8
    return sorted(rates, key=lambda r: r[-1])


def rotation():
    pairs = list(combinations(range(8), 2))

    def skew(i, j):
        t = zeros(8)
        t[i, j] = 1
        t[j, i] = -1
        return t

    a = skew(0, 1)
    T = zeros(28)
    for r, pair in enumerate(pairs):
        b = skew(*pair)
        c = a * b - b * a
        for i, key in enumerate(pairs):
            T[i, r] = c[key]
    assert T**3 == -T and trace(T * T) == -12
    return T


def average(k):
    # Independent uniform simplex moment by the rising factorial update.
    m = Rational(1)
    r = 4
    for e in k:
        for j in range(1, e + 1):
            m *= Rational(j, r)
            r += 1
    return m


def compress():
    weights = [average([int(i < 2) + int(i == j) for i in P]) for j in P]
    V = sum((weights[i] * wedge(4, 2, i, i) for i in P), zeros(6))
    T1 = 2 * V
    T2 = 2 * (average([1, 1, 0, 0]) * eye(6) - V)
    # In isometric frames D=2 since hD=8 and h=2D^*.
    D = zeros(12)
    D[6:, :6] = 2 * eye(6)
    h = 2 * D.T
    assert D * h + h * D == 8 * eye(12)
    T = Matrix.diag(T1, T2)
    M = D * T - T * D
    S = Matrix.diag(-eye(6), eye(6))
    P8 = h / 8
    a = rotation()
    answer = []
    for n in range(2, 19, 2):
        x = trace(S * (M * P8) ** n)
        assert -trace(S * (P8 * M) ** n) == x == Rational(2, 30**n)
        answer.append([n, str(x * trace(a**n) / (2 * n))])
    return dict(compression=list(map(str, (T1 - T2).diagonal())), shifted_loop=answer)


def remainder():
    q = Fraction(11, 10) ** 14 / 2**17
    assert q < Fraction(1, 2)
    assert sum(j**14 for j in range(1, 11)) + 10**14 < 10**15
    r = Fraction(8 * 10**15 * 16, 2**64)
    r2 = Fraction(8 * 10**15 * 2 * 15**2, 2**80)
    assert r < Fraction(1, 100) and r2 < Fraction(1, 2**18)
    return dict(uniform=str(r), bubble=str(r2))


if __name__ == "__main__":
    print(json.dumps(dict(small_open=low(), **compress(), **remainder()), indent=2))
