"""Exact restrictions at zero and infinity and independent low-order integrals."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

import sympy as sp


def incidence(n, edges):
    D = sp.zeros(len(edges), n)
    for i, (a, b) in enumerate(edges):
        D[i, a] = 1
        if b < n:
            D[i, b] = -1
    return D


def solve(D, C, t, P, W):
    # One row for each grounded vertex and each independent voltage.
    assert C * D == sp.zeros(C.rows, D.cols)
    rhs = P.col_join((sp.zeros(C.rows, 1)).row_join(C * W / 4))
    return D.T.col_join(C * sp.diag(*t)).inv() * rhs


def restrict(short):
    x = sp.Symbol("x", positive=True)
    if short:
        # A triangle on one of two lines. The long input is supplied at
        # the second vertex of the triangle. The first ghost is internal.
        D = incidence(3, [(0, 1), (0, 3), (1, 3), (2, 1), (2, 3)])
        C = sp.Matrix([[1, -1, 1, 0, 0], [0, 0, -1, -1, 1]])
        b = sp.Matrix([0, -11 * x - 17, -17, 0, 0])
        W = sp.Matrix([0, -5, -5, 0, -13])
        P = sp.Matrix([[3, 7], [0, 0], [-5, 2]])
        t = [2, 3, 5, 7, 11]
        ratio = [x] * 3 + [1] * 2
        perrow = [1 / x, 1]
        ni, ei = 1, 3
    else:
        # Two finite one-input trees on a single outer triangle.
        D = incidence(4, [(0, 4), (0, 4), (1, 4), (1, 4), (2, 3), (2, 0), (3, 1)])
        C = sp.Matrix(
            [[-1, 1, 0, 0, 0, 0, 0], [0, 0, -1, 1, 0, 0, 0], [-1, 0, 1, 0, 1, -1, 1]]
        )
        b = sp.Matrix([-11 - 17 - 23 / x, -17 - 23 / x, -17, 0, 0, 0, 0])
        W = sp.Matrix([-3, -5, -7, -13, 0, 0, 0])
        P = sp.Matrix([[0, 0], [0, 0], [3, 7], [-5, 2]])
        t = [2, 3, 5, 7, 11, 13, 17]
        ratio = [1] * 4 + [1 / x] * 3
        perrow = [1, 1, x]
        ni, ei = 2, 4
    assert C * D == sp.zeros(C.rows, D.cols)
    scale = sp.diag(*perrow)
    T = sp.diag(*ratio)
    A = scale * C * T
    beta = scale * C * b
    V = scale**2 * C * T**2 * sp.diag(*t)
    B = scale**2 * C * W / 4

    def face(q):
        return q.applyfunc(lambda a: sp.cancel(a).subs(x, 0))

    assert face(A) == sp.diag(C[:ni, :ei], C[ni:, ei:])
    assert face(beta) == sp.Matrix([11, 17] if short else [11, 17, 23])
    assert face(B) == sp.Matrix([0, -2] if short else [Q(-1, 2), Q(-3, 2), 0])
    Y = face(D.T.col_join(V)).inv() * P.col_join(sp.zeros(C.rows, 1).row_join(face(B)))
    # Successive solution on the two sides of the face.
    if short:
        outer = solve(
            sp.Matrix([1, 1]),
            sp.Matrix([[-1, 1]]),
            t[3:],
            P[2:, :],
            sp.Matrix([-5, -13]),
        )
        inner = solve(
            D[:ei, :2],
            C[:ni, :ei],
            t[:ei],
            P[:1, :].col_join(outer[:1, :]),
            sp.zeros(ei, 1),
        )
        assert -(W.T * Y)[0, 1] == 5 * (P[0, 1] + outer[0, 1]) + 13 * outer[1, 1]
    else:
        outer = solve(D[ei:, 2:], C[ni:, ei:], t[ei:], P[2:, :], sp.zeros(3, 1))
        trees = [
            solve(
                sp.Matrix([1, 1]),
                sp.Matrix([[-1, 1]]),
                t[2 * k : 2 * k + 2],
                outer[k + 1 : k + 2, :],
                W[2 * k : 2 * k + 2, :],
            )
            for k in range(2)
        ]
        inner = trees[0].col_join(trees[1])
        assert all((q[0, 0] * q[1, 1] - q[1, 0] * q[0, 1]) != 0 for q in trees)
    assert Y == inner.col_join(outer)
    # A nonzero spatial jump in the short triangle would instead suppress it.
    if short:
        G = A * sp.diag(*t) * A.T
        alt = W.copy()
        alt[1] -= 1
        bad = scale * C * alt
        energy = (bad.T * G.inv() * bad)[0, 0] / 4
        assert sp.limit(x**2 * energy, x, 0) == Q(1, 40)
    print("zero" if short else "infinity", "affine split, currents", Y.tolist())


def single():
    a, b, p, q, W = sp.symbols("t1 t2 p q W", positive=True)
    C = sp.Matrix([[-1, 1]])
    Y = solve(sp.Matrix([1, 1]), C, [a, b], sp.Matrix([[p, q]]), sp.Matrix([0, -W]))
    minor = C * sp.diag(*Y[:, 0])
    jac = sp.factor(minor.col_join(C * sp.diag(*Y[:, 1])).det())
    assert sp.cancel(jac - p * W / (4 * (a + b))) == 0 and sp.cancel(Y.det() + jac) == 0
    assert sp.cancel(Y[1, 1] - (a * q - W / 4) / (a + b)) == 0
    count = 0
    # t1/(t1+t2) is the weight of the second probe. Integrate this
    # fraction and the inverse time against the radial exponential.
    for degree, d, n in product(range(1, 10), range(7), range(7)):
        if d >= degree:
            continue
        ell = degree - d - 1
        for i, j in product(range(ell + 1), range(n + 1)):
            # First probe receives i transverse and j longitudinal powers.
            left = i + j
            right = ell + n - left
            beta = Q(factorial(left) * factorial(right), factorial(left + right + 1))
            result = (
                Q(
                    (-1) ** d * factorial(d) * factorial(degree) * factorial(n),
                    factorial(i) * factorial(ell - i) * factorial(j) * factorial(n - j),
                )
                * beta
            )
            expected = (
                Q((-1) ** d * factorial(d) * factorial(degree), factorial(ell))
                * comb(ell, i)
                * comb(n, j)
            )
            # Independent expansion of the mean (s+(1-s)) by powers of s.
            expected *= sum(
                Q((-1) ** k * comb(left, k), right + k + 1) for k in range(left + 1)
            )
            assert result == expected
            if n == 0:
                assert result == Q(
                    (-1) ** d * factorial(d) * factorial(degree), factorial(degree - d)
                )
            count += 1
    print(
        "one vertex, all placements of transverse and longitudinal profile powers",
        count,
    )


def paired():
    t = sp.symbols("t1:5", positive=True)
    D = incidence(2, [(0, 2), (0, 2), (0, 1), (1, 2)])
    C = sp.Matrix([[-1, 1, 0, 0], [-1, 0, 1, 1]])
    W = sp.Matrix([0, -1, 0, 0])
    Y = solve(D, C, t, sp.Matrix([[0, 0], [1, 0]]), W)
    U = (C * sp.diag(*t) * C.T).det()
    K = (C * sp.diag(*Y[:, 0])).col_join(C * sp.diag(*Y[:, 1]))
    assert sp.cancel(K.det(method="domain-ge") - t[0] * t[3] / (16 * U**2)) == 0
    # Two time orders of the repeated line pair by reflection. Sum all
    # total orders for the symmetric coefficient, including 2! from z^2.
    signed = -2 * t[0] * t[3] / (16 * U**4)
    rho, p, theta, lam = sp.symbols("rho p theta lam", positive=True)
    mu = lam * (1 - theta) / p
    precisions = [lam * theta / p, lam / (1 - p), mu / (1 - rho), mu / rho]
    values = [1 / (4 * q) for q in precisions]
    sub = dict(zip(t, values, strict=True))
    jac = sp.factor(
        sp.Matrix(values).jacobian([rho, p, theta, lam]).det(method="domain-ge")
    )
    measure = sp.factor(signed.subs(sub) * jac)
    assert sp.factor(measure**2 - (2 * rho * theta * lam) ** 2) == 0
    B = Y.subs(sub)
    for i, y in zip([0, 1, 3], [theta * lam, -lam, (1 - theta) * lam], strict=True):
        assert sp.cancel(B[i, 1] - y) == 0
    # Linear response to the w input is the same as that to the z input.
    mean = [rho * (1 - p) * theta, rho * p, 1 - rho + rho * (1 - p) * (1 - theta)]
    for i, y in zip([0, 1, 3], mean, strict=True):
        assert sp.cancel(B[i, 0] - y) == 0
    count = 0
    for i, j, k in product(range(7), repeat=3):
        # Radial moment followed by the theta integral in the monomial basis.
        val = -Q(
            (-1) ** k * factorial(i + j + k + 1),
            factorial(i) * factorial(j) * factorial(k),
        )
        val *= sum(Q((-1) ** r * comb(j, r), i + 2 + r) for r in range(j + 1))
        assert val == -Q((-1) ** k * (i + 1) * comb(i + j + k + 1, k), i + j + 2)
        count += 1
    print("two vertices, repeated line, exact density and longitudinal jets", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    restrict(True)
    restrict(False)
    single()
    paired()
