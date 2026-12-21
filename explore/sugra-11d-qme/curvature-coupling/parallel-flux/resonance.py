"""Harmonic masses, parity, integral levels and the rank-three family."""

import sys
from itertools import product
from math import prod
from pathlib import Path

import sympy as sp
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rank_three import divisors, verify_level


def kinetic():
    a, b, z, w = sp.symbols("a b z w", real=True)

    def boost(t):
        return sp.Matrix([[sp.cosh(t), -sp.sinh(t)], [-sp.sinh(t), sp.cosh(t)]])

    G = boost(z) * sp.diag(a, -b) * boost(w)
    V = G[0, 1] ** 2 + G[1, 0] ** 2
    target = (
        (a - b) ** 2 * sp.sinh(z + w) ** 2 + (a + b) ** 2 * sp.sinh(z - w) ** 2
    ) / 2
    assert sp.expand(sp.expand_trig(V - target)) == 0
    mass = sp.hessian(V, (z, w)).subs({z: 0, w: 0}) / 2
    x = sp.symbols("x")
    assert (
        sp.expand(mass.charpoly(x).as_expr() - (x - (a - b) ** 2) * (x - (a + b) ** 2))
        == 0
    )
    print("fixed-volume boost mass matrix", mass)
    total = 2 * sp.expand(
        sum(i * i + j * j for i, j in product([0, a, a], [b] + 18 * [0]))
    )
    assert total == 76 * a**2 + 6 * b**2
    print("sum of scalar squared masses", total)
    gaps = {}
    for A in range(2, 24, 2):
        B = 48 - 2 * A
        if A != B:
            gaps[A] = min(A, B, (sp.sqrt(A) - sp.sqrt(B)) ** 2)
    assert all(gaps[A] > gaps[14] for A in gaps if A != 14)
    print("minimum away from equality", sp.expand(gaps[14]), "at 14 20")


def even():
    mats = []
    for x, y, z in product(range(2), repeat=3):
        mats.append(fmpz_mat([[0, z, y], [z, 0, x], [y, x, 0]]))
    for Q, R in product(mats, repeat=2):
        C = Q * R
        assert (
            int(C.charpoly()[1]) % 2 == (sum(int(C[i, i]) for i in range(3)) // 2) % 2
        )
    print("even form pairs modulo two", len(mats) ** 2)


def levels(n):
    admitted = []
    excluded = []
    for ds in product(divisors(n), repeat=3):
        a, b, c = ds
        if b % a or c % b or n % (4 * a * a) or n**3 % (4 * prod(ds) ** 2):
            continue
        for i, z in enumerate(ds):
            x, y = ds[(i + 1) % 3], ds[(i + 2) % 3]
            if n % (x * y) or n % (4 * z * z):
                continue
            Q = fmpz_mat([[0, 1, 0], [1, 0, 0], [0, 0, 2]])
            R = fmpz_mat(
                [[0, n // (x * y), 0], [n // (x * y), 0, 0], [0, 0, n // (2 * z * z)]]
            )
            N = fmpz_mat([[x, 0, 0], [0, y, 0], [0, 0, z]])
            assert Q * N * R * N.transpose() == fmpz_mat(
                [[n, 0, 0], [0, n, 0], [0, 0, n]]
            )
            verify_level(Q, R, N, ds)
            admitted.append(ds)
            break
        else:
            excluded.append(ds)
    assert excluded == ([(1, 4, 8)] if n == 16 else [])
    print("charge", 3 * n // 2, "types", len(admitted), admitted)
    return len(admitted)


def family():
    j = sp.symbols("j", integer=True, positive=True)
    Q = sp.diag(4, 4, -4)
    p = sp.Matrix([j + 1, 0, j])
    r = sp.Matrix([j, 0, j + 1])
    u = sp.Matrix([0, 1, 0])
    pt = sp.Matrix([j + 1, 0, -j])
    rt = sp.Matrix([-j, 0, j + 1])
    d = 2 * j + 1
    for v, w in [(p, r), (pt, rt)]:
        L = sp.Matrix.hstack(v, u, w)
        assert sp.expand(L.T * Q * L) == sp.diag(4 * d, 4, -4 * d)
        assert sp.expand(L.det()) == d
        assert sorted(
            sp.Matrix.hstack(v, u)[[0, 1], :].det().as_poly(j).all_coeffs()
        ) == [1, 1]
        assert abs(sp.Matrix.hstack(v, u)[[1, 2], :].det()) == j
    assert sp.expand(p * pt.T + d * u * u.T + r * rt.T) == d * sp.eye(3)
    assert sp.expand(d - 2 * j) == 1
    assert (Q * Q).trace() / 2 == 24
    null = sp.Matrix([1, 0, 1])
    assert (null.T * Q * null)[0] == 0
    assert sp.expand((p.T * Q * null)[0]) == 4
    other = sp.Matrix([1, 0, -1])
    assert (null.T * Q * Q * other)[0] == 0
    assert sp.expand((pt.T * Q * other)[0]) == 4
    assert sp.expand((j + 1) ** 2 - j**2 - d) == 0
    assert sp.expand((j + 1) + j) == d
    print(
        "fixed integral tensor, denominator",
        d,
        "period Gram",
        4 * d,
        4,
        "negative norm",
        -4 * d,
    )


if __name__ == "__main__":
    assert __debug__
    kinetic()
    even()
    assert sum(levels(n) for n in range(4, 17, 4)) == 32
    family()
