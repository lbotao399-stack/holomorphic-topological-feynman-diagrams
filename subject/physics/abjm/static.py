"""Static magnetic particles. Check the bispinors, determinant identities and Bianchi equation."""

from itertools import combinations
from math import factorial

from sympy import (
    I,
    Matrix,
    Rational,
    cancel,
    diff,
    eye,
    factor,
    kronecker_product,
    symbols,
)

from geometry import profile


def equal(a, b=0):
    residual = factor(a - b)
    assert residual == 0 or cancel(residual) == 0, residual


def times(v, w):
    ans = {}
    for p, a in v.items():
        for q, b in w.items():
            if set(p) & set(q):
                continue
            key = tuple(sorted(p + q))
            sign = (-1) ** sum(i > j for i in p for j in q)
            ans[key] = ans.get(key, 0) + sign * a * b
    return ans


def add(*terms):
    result = {}
    for c, v in terms:
        for p, a in v.items():
            result[p] = result.get(p, 0) + c * a
    return result


def exponential(v):
    term = {(): 1}
    parts = [(1, term)]
    for n in range(1, 4):
        term = times(term, v)
        parts.append((Rational(1, factorial(n)), term))
    return add(*parts)


def check_forms(v, w):
    for p in v.keys() | w.keys():
        equal(v.get(p, 0), w.get(p, 0))


def spinors():
    # Half-angle variables. The rational parametrizations give identities
    # for all angles by continuity.
    t, r = symbols("tan_t tan_half_psi", real=True)

    def unit(z):
        return (1 - z * z) / (1 + z * z), 2 * z / (1 + z * z)

    C, S = unit(t)
    c, s = unit(r)
    U, V = c * c - s * s, 2 * c * s
    # Euclidean Hermitian gamma matrices. eta = |000>, chi = -|110>.
    sigma1 = Matrix([[0, 1], [1, 0]])
    sigma2 = Matrix([[0, -I], [I, 0]])
    sigma3 = Matrix.diag(1, -1)
    gamma = [
        kronecker_product(*([sigma3] * i + [a] + [eye(2)] * (2 - i)))
        for i in range(3)
        for a in (sigma1, sigma2)
    ]
    basis = Matrix.hstack(eye(8)[:, 0], -eye(8)[:, 6])
    products = {}
    for size in (0, 2, 4, 6):
        for p in combinations(range(6), size):
            M = eye(8)
            for i in p:
                M = M * gamma[i]
            products[p] = basis.H * M.H * basis

    def bilinear(a, b):
        # Eight times the form, with the common warp and phase suppressed.
        return {p: (b.H * op * a)[0] for p, op in products.items()}

    j = {(0, 1): 1, (2, 3): 1}
    z = {(4, 5): 1}
    re = {(0, 3): -1, (1, 2): -1}
    im = {(0, 2): 1, (1, 3): -1}
    X = add((C, j), (-S, re))
    left = Matrix([c, I * s])
    right = Matrix([c, -I * s])
    rot = I * Matrix([[-C, S], [S, C]])
    for spinor in (left, right):
        pair = Matrix.hstack(spinor, rot * spinor)
        gram = Matrix([[1, -I * C * U], [I * C * U, 1]])
        assert (pair.H * pair - gram).applyfunc(factor).is_zero_matrix
    check_forms(
        bilinear(left, right),
        add((U, exponential(add((-I / U, j), (V / U, re), (-I, z))))),
    )
    jp = add((C * C - S * S, j), (-2 * C * S, re))
    rep = add((-2 * C * S, j), (-(C * C - S * S), re))
    check_forms(
        bilinear(rot * left, rot * right),
        add((U, exponential(add((-I / U, jp), (V / U, rep), (-I, z))))),
    )

    # Odd pure spinor: coefficients of 1,j,Re omega,Im omega,j^2
    # before wedging z. Here the phase product is -exp(i theta).
    def odd(l, r):
        a, b = l
        x, y = r
        return Matrix(
            [
                a * y - b * x,
                -I * (b * x + a * y),
                I * (a * x - b * y),
                -a * x - b * y,
                (b * x - a * y) / 2,
            ]
        )

    target = Matrix([-I * V, 0, I * U, -1, I * V / 2])
    assert (odd(left, right) - target).applyfunc(factor).is_zero_matrix
    change = Matrix.diag(1, 1, 1, -1, 1)
    change[1:3, 1:3] = Matrix(
        [[C * C - S * S, -2 * C * S], [-2 * C * S, -(C * C - S * S)]]
    )
    assert (
        (odd(rot * left, rot * right) - change * target)
        .applyfunc(factor)
        .is_zero_matrix
    )

    a = S * V + I * C
    b = C * V - I * S
    common = times(
        add((a, {(): 1}), (-a / 2, times(X, X)), (U, X)), exponential(add((-I, z)))
    )
    transverse = times(add((b, im)), exponential(add((-I, z))))
    check_forms(bilinear(left, rot * right), add((1, common), (1, transverse)))
    check_forms(bilinear(rot * left, right), add((-1, common), (1, transverse)))
    check_forms(
        common,
        add(
            ((a - I * U) / 2, exponential(add((I, X), (-I, z)))),
            ((a + I * U) / 2, exponential(add((-I, X), (-I, z)))),
        ),
    )
    for sign in (-1, 1):
        equal(
            (a + sign * I * U) * (a + sign * I * U).conjugate(), (1 + sign * C * U) ** 2
        )
    # Relative omega term of (B.28) read literally cannot give (A.8).
    literal = bilinear(Matrix([c, -s]), Matrix([c, s]))
    assert factor(literal[(0, 3)]) == 0 and factor(bilinear(left, right)[0, 3]) != 0
    print(
        "Clifford check: all 32 even components in both frames and both crossed bilinears"
    )
    print(
        "Both Gram matrices, odd forms and two calibration weights passed; literal (B.28) fails"
    )


def determinants():
    t, r, f, v, a, b, c, d, m, n = symbols("t r f v a b c d m n", real=True)
    C, S = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    U, V = (1 - r * r) / (1 + r * r), 2 * r / (1 + r * r)
    A = S * V + I * C

    def square(x):
        return x * x.conjugate()

    G = Matrix([[0, f, a, b], [-f, 0, c, d], [-a, -c, 0, v], [-b, -d, -v, 0]])
    pf = f * v - a * d + b * c
    excess = (eye(4) + G).det() - square(A * (pf - I * f) + U * (v - I))
    equal(
        excess,
        (S * U * f - V) ** 2
        + (S * U * pf - V * v) ** 2
        + a * a
        + b * b
        + c * c
        + d * d
        - 2 * C * U * (a * d - b * c),
    )
    equal(1 + f * f - square(A * f + U), (S * U * f - V) ** 2)
    equal(
        (1 + m * m) * (1 + n * n) - square(A * (m * n - 1) + U * (m + n)),
        (S * U * (m * n - 1) - V * (m + n)) ** 2,
    )
    equal(A * V / (S * U) + U, (1 + I * C * V / S) / U)
    print("D4 full magnetic determinant and D6 horizontal eigenvalue identities passed")


def bianchi():
    y, h, v = symbols("y h v", real=True)
    W, C, u1, u2, x2, s2 = profile(y, h)
    p2 = 3 * h
    warp = W / (3 * (1 - h * y**2))
    # f=tan(2 psi)/sin(2 t) = psi_1*y*sqrt(warp)
    equal(s2 / ((1 - s2) * (1 - x2)), p2 * y**2 * warp)
    # psi_1/L^2 times the J1,J2 and dy wedge connection components
    # of F_2/F_0 + f X, using the same periods as geometry.py
    a = -(2 * C + u1) / (4 * y) - p2 * y * warp * u1 / 4
    b = (2 * C + u2) / (4 * y) + p2 * y * warp * u2 / 4
    z = (1 + C) * (2 * C * (u1 + u2) + 3 * u1 * u2) / (2 * u1 * u2 * y**2)
    a, b, z = map(factor, (a, b, z))
    equal(diff(a, y) + z, p2 * y * y / 2)
    equal(diff(b, y) - z, -p2 * y * y / 2)
    equal(factor(a).subs(y, 1), h - 1)
    equal(factor(b).subs(y, -1), h - 1)
    p = symbols("psi_1", real=True)
    primitive = v * y / 2 - p * y**3 / 6
    equal(diff(primitive, y), (v - p * y * y) / 2)
    north = primitive.subs(y, 1)
    equal((primitive + north).subs(y, -1))
    equal((north - primitive).subs(y, 1))
    equal(((primitive + north) * (north - primitive)).subs(y, 0), north**2)
    print(
        "Bianchi components: +(psi_1 y^2-v)/2 and its negative; smooth-endpoint solution passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    spinors()
    determinants()
    bianchi()
