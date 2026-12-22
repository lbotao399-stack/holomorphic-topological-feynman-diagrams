"""Exact finite checks for the heat-scale comparison. Requires SymPy."""

from itertools import product
from math import comb
from sympy import (
    I,
    Matrix,
    diag,
    eye,
    simplify,
    sqrt,
    symbols,
    integrate,
    limit,
    Rational,
    Float,
)


def zero(label, values):
    count = 0
    for result in values:
        entries = result if isinstance(result, Matrix) else (result,)
        for entry in entries:
            count += 1
            if simplify(entry).has(Float) or simplify(entry) != 0:
                raise AssertionError((label, entry))
    print(label, count, "equalities")


# Two fundamental cycles with a common path and three non-root vertices.
B = Matrix([[1, 0, 0], [-1, 1, 0], [0, -1, 0], [0, -1, 1], [0, 0, -1]])
C = Matrix([[1, 1, 1, 0, 0], [1, 1, 0, 1, 1]])
if B.T.col_join(C).det() < 0:
    C[1, :] = -C[1, :]
root_t = diag(1, 2, 3, 4, 5)
t = root_t**2
Lamb = B.T * t.inv() * B
L = Lamb.inv() * B.T * t.inv()
M = C * t * C.T
U = M.det()
R = M.cholesky().T.inv()
F = root_t * C.T * R
Pi = eye(5) - F * F.T
kappa = Matrix([2, -3, 5])
w = L.T * kappa
b = 9


def exterior():
    zero(
        "cycle splitting",
        [
            C * B,
            L * B - eye(3),
            L.col_join(C).det() - 1,
            Lamb.det() * t.det() - U,
            L * t * L.T - Lamb.inv(),
        ],
    )
    # Eliminate all relative exterior differentials directly on complete determinants.
    results = []
    for ntest in range(4):
        ncol = 2 + ntest
        phi = Matrix(5, ncol, lambda i, j: ((2 * i + 1) ** (j + 1) + i * j) % 17 - 4)
        test_y = Matrix(ntest, 3, lambda i, j: ((3 * i + 2) ** (j + 2) + j) % 11 - 2)
        test_par = Matrix(
            ntest, ncol, lambda i, j: ((2 * i + 5) ** (j + 1) + i) % 13 - 3
        )
        whole = B.row_join(-phi).col_join(test_y.row_join(test_par))
        reduced = (-C * phi).col_join(test_par + test_y * L * phi)
        if whole.det() == 0:
            raise AssertionError("degenerate test")
        results.append(whole.det() - reduced.det())
    zero("relative exterior determinants", results)


def holomorphic():
    # Complex, noncommuting metric and metric variation.
    basis = Matrix(
        [
            [1, I, 0, 2, 1],
            [0, 1, 1, 0, -I],
            [0, 0, 1, 2, 0],
            [0, 0, 0, 1, I],
            [0, 0, 0, 0, 1],
        ]
    )
    metric = basis * basis.H
    dmetric = diag(1, 2, 3, 4, 5)
    dmetric[1, 4] = I
    dmetric[4, 1] = -I
    if metric * dmetric == dmetric * metric:
        raise AssertionError("commuting metrics")
    # In real coordinates the inverse heat matrix has these four blocks.
    real, imag = metric.inv().as_real_imag()
    real_matrix = real.row_join(imag).col_join((-imag).row_join(real))
    cov = 2 * real_matrix.inv()
    z = eye(5).row_join(I * eye(5))
    zero(
        "complex Wick contractions",
        [
            z.conjugate() * cov * z.conjugate().T,
            z.conjugate() * cov * z.T - 4 * metric,
            real_matrix.det() * metric.det() ** 2 - 1,
        ],
    )
    source = Matrix(3, 5, lambda i, j: 2 * i - j + I * (i + 1) * (j + 1))
    y = L.T * source
    results = [C * t * y, B.T * y - source]
    # The five time tangents involve the same metric tangent, which need not commute.
    for k in range(5):
        dt = diag(*[int(i == k) for i in range(5)])
        dInv = -t.inv() * dt * t.inv()
        dL = Lamb.inv() * B.T * dInv * (eye(5) - B * L)
        dy = dL.T * source
        dJ = (C * C.T).inv() * C * dy
        changed = C * (dt * y * metric.T + t * y * dmetric.T)
        results.extend([dy - C.T * dJ, M.inv() * changed * metric.T.inv() + dJ])
    zero("complex metric and voltage variation", results)


def real():
    cov = 2 * b * B * Lamb.inv() * B.T
    mean = 2 * I * b * B * Lamb.inv() * kappa
    res = [
        R.det() ** 2 * U - 1,
        F.T * F - eye(2),
        F.T * Pi,
        Pi * Pi - Pi,
        root_t.inv() * cov * root_t.inv() / b - 2 * Pi,
    ]
    for k in range(6):
        dt = diag(*[int(i == k) for i in range(5)])
        db = int(k == 5)
        logder = (dt * t.inv() + eye(5) * db / b) / 2
        droot = sqrt(b) * logder * root_t
        dM = C * dt * C.T
        # Choose an orthonormal-frame derivative. The result is independent of its vertical part.
        dR = -R * (R.T * dM * R) / 2
        dF = dt * root_t.inv() * C.T * R / 2 + root_t * C.T * dR
        direct = L.col_join(R.T * C / sqrt(b)) * logder
        predicted_mean = (2 * I * sqrt(b) * L * droot * root_t * w).col_join(
            2 * I * F.T * droot * w
        )
        predicted_noise = (L * droot * Pi).col_join(dF.T * Pi)
        res.extend(
            [
                dF.T * F + F.T * dF,
                direct * mean - predicted_mean,
                direct * sqrt(b) * root_t * Pi - predicted_noise,
                direct * cov * direct.T - 2 * predicted_noise * predicted_noise.T,
            ]
        )
    zero("real means and covariances", res)


def corner():
    # Collapse edges 1,2,3 while keeping the two remaining times positive.
    s = symbols("s", positive=True)
    r = diag(s, 2 * s, 3 * s, 4, 5)
    t0 = r**2
    l0 = ((B.T * t0.inv() * B).inv() * B.T * t0.inv()).applyfunc(simplify)
    frame = (r * C.T * diag(1 / (3 * s), Rational(1, 5))).applyfunc(simplify)
    gram = frame.T * frame
    pi = (eye(5) - frame * gram.inv() * frame.T).applyfunc(simplify)
    rows = [l0, frame, pi, pi.diff(s), l0.diff(s)]
    # Every denominator is nonzero at the corner after exact cancellation.
    for m in rows:
        for a in m:
            if a.as_numer_denom()[1].subs(s, 0) == 0:
                raise AssertionError(("singular corner", a))
    small_B = B[:3, :2]
    small_T = t[:3, :3]
    small_L = (small_B.T * small_T.inv() * small_B).inv() * small_B.T * small_T.inv()
    # The limiting left inverse routes the source of the remaining vertex through the collapsed block.
    lcorner = l0.subs(s, 0)
    zero(
        "partial collapse",
        [
            gram[0, 1].subs(s, 0),
            pi[:3, 3:].subs(s, 0),
            lcorner[:2, 3:],
            lcorner[:2, :3] - small_L,
            lcorner * B - eye(3),
            lcorner[:2, :] * t0.subs(s, 0) * lcorner.T,
        ],
    )


def lower():
    res = []
    for n in range(1, 27):
        for j in range(1, n + 1):
            forms = (-1) ** (n - 1 + comb(n - 1, 2) + j - 1)
            letters = (-1) ** (comb(n, 2) - (j - 1))
            res.append(forms - letters)
    zero("marked orientations", res)
    # The component missing dx on xyz=delta. Use independent monomials including logarithmic cases.
    x, y, d = symbols("x y d", positive=True)
    res = []
    for a, b0, c in product(range(3), repeat=3):
        expr = integrate(
            integrate((d / (x * y)) ** a * x**b0 * y**c, (y, d / x, 1)), (x, d, 1)
        )
        res.append((b0 + 1) * (c + 1) * limit(expr, d, 0, dir="+") - int(a == 0))
    zero("lower-section monomial limits", res)


if __name__ == "__main__":
    exterior()
    holomorphic()
    real()
    corner()
    lower()
