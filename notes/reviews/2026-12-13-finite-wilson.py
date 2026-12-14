"""Exact checks on the finite-angle Wilson reductions without importing the solvers."""

import json
from itertools import combinations
import sympy as s
from flint import fmpq, fmpq_poly


def verify(*values):
    for item in values:
        assert s.cancel(item) == 0, item


def paths():
    # Read off the two moments as components of a three-dimensional inverse,
    # with independent sources on every coordinate face.
    x, y, z, l, u, v, a, b, d = s.symbols("x y z l u v a b d")
    t = s.Matrix([[x, z], [z, y]])
    f = s.Matrix([u, v])
    cov = t.row_join(l * f).col_join(s.Matrix([[l * u, l * v, 1]]))
    moments = cov.inv() * s.Matrix([a, b, d])
    r = (f.T * t.inv() * f)[0]
    B = (f.T * t.inv() * s.Matrix([a, b]))[0]
    verify(
        moments[2] - (d - l * B) / (1 - l * l * r),
        u * moments[0] + v * moments[1] - (B - l * r * d) / (1 - l * l * r),
    )
    A = 1 - u * v
    D = 1 + (x + u) ** 2
    k2 = 4 * l * (1 - l)
    factors = (l * u * D + x, x + u + v - l * v * D, l * A * D - x * (x + u + v))
    verify(
        *(
            s.discriminant(h, x) - p
            for h, p in zip(
                factors, (1 + k2 * u * u, 1 + k2 * v * v, (u + v) ** 2 + k2 * A * A)
            )
        ),
        factors[2].subs(l, 1) - (A - v * x) * (u * x + 1 + u * u)
    )
    return [3, len(factors)]


def sectors():
    # Sine and cosine encoded by slope t. Radius eliminated BEFORE cone faces.
    t, m, D, l, b = s.symbols("t m D l b")
    h = (l * t + m) / s.sqrt(D * (1 + t * t))
    k = (1 + t * t) * h.diff(t)
    verify(
        k - (l - m * t) / s.sqrt(D * (1 + t * t)),
        (1 + t * t) * k.diff(t) + h,
        D * (1 - h * h - k * k) - (D - l * l - m * m),
    )
    r, q, a = s.symbols("r q a")  # h, h', arccos(-h)
    e = 1 - r * r
    root = s.sqrt(e)
    primitive = q * a / root
    deriv = primitive.diff(r) * q - primitive.diff(q) * r + primitive.diff(a) * q / root
    verify(
        1 - deriv - (1 - r * r - q * q) * (1 / e + r * a / root**3),
        k.subs(t, 1 / b) ** 2 * (1 + b * b) * D - (l * b - m) ** 2,
    )
    # Independent left inverse to measured extreme chambers + row/column sums.
    M = s.eye(9)
    obs = s.Matrix.vstack(
        *(M[i, :] for i in [0, 2, 6, 8]),
        *(sum((M[3 * i + j, :] for j in range(3)), s.zeros(1, 9)) for i in range(3)),
        *(sum((M[3 * i + j, :] for i in range(3)), s.zeros(1, 9)) for j in [0, 2])
    )
    assert abs(obs.det()) == 1
    # Arbitrary quartic variation, including lower terms in the mixed sums.
    F = sum(s.Symbol("t" + str(i)) * t**i for i in range(5))
    B = s.cancel(
        (F.diff(t) + F.diff(t).subs(t, b)) / (2 * (t - b))
        + (F.subs(t, b) - F) / (t - b) ** 2
    )
    assert s.Poly(B, t).degree() == 2
    return [int(obs.det()), s.Poly(B, t).degree()]


def conic():
    A, b, z, c = s.symbols("A b z c")
    k = 1 - c * c
    f = [
        1 + b * b,
        1 + z * b * b,
        z - c * c + k * b * b,
        z - c * c + k * z * b * b,
        z - c * c + z * b * b,
        1 + k * b * b,
        z * (1 + b * b) * (z + b * b) - c * c * (z - 1) ** 2 * b * b,
    ]
    n = 0
    for q in (b, -b):
        h = (z + A * A) * (1 + b * b) - c * c * (1 + q * A) ** 2
        verify(s.discriminant(h, A) + 4 * f[0] * f[3])
        for a, y in [
            (0, f[4]),
            (-1 / q, f[0] * f[1] / b**2),
            (q, f[0] * f[2]),
            (z * q, f[1] * f[3]),
            (-z / q, f[6] / b**2),
        ]:
            verify(h.subs(A, a) - y)
            n += 1
        for factor, v in [
            (z + A * A, -c * c * (1 + q * A) ** 2),
            (z - c * c + k * A * A, c * c * (A - q) ** 2),
            ((A - q) ** 2 + (z - 1) * (1 + q * q), k * (1 + q * A) ** 2),
        ]:
            verify(s.rem(h - v, factor, A))
            n += 1
    return n


def variation(c, z):
    # Assemble the entire unnormalized connection by solving for the
    # reduction matrix on the polynomial basis. Keep its trace and parity.
    X = fmpq_poly([0, 0, 1])
    k = 1 - c * c
    values = [
        (1 + X, 0),
        (1 + z * X, X),
        (z - c * c + k * X, 1),
        (z - c * c + k * z * X, 1 + k * X),
        (z - c * c + z * X, 1),
        (1 + k * X, 0),
        (
            z * (1 + X) * (z + X) - c * c * (z - 1) ** 2 * X,
            (1 + X) * (2 * z + X) - 2 * c * c * (z - 1) * X,
        ),
    ]
    m = 0
    size = 0
    for mask in range(1, 128):
        f, g = fmpq_poly([1]), fmpq_poly([])
        for i, (u, v) in enumerate(values):
            if mask >> i & 1:
                f, g = f * u, g * u + f * v
        df = f.derivative()
        one, inv, _ = df.xgcd(f)
        assert one == 1
        d = f.degree()
        tr = 0
        size = max(size, d // 2)
        for j in range(d - 1):
            U = fmpq_poly([0] * j + [1])
            V = (inv * U * g) % f
            R, re = divmod(V * df - U * g, 2 * f)
            assert not re
            R -= V.derivative()
            assert R.degree() <= d - 2
            assert all(R[i] == 0 for i in range((j + 1) % 2, d - 1, 2))
            assert 2 * R * f + 2 * V.derivative() * f - V * df == -U * g
            tr += R[j]
            m += 1
        assert 2 * f[d] * tr == -(d - 1) * g[d]
    return [127, m, size]


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                path_faces_quadratics=paths(),
                ordering_determinant_and_quartic_degree=sectors(),
                conic_values=conic(),
                connection_subsets_rows_max_block=[
                    variation(fmpq(3, 5), 4),
                    variation(fmpq(-5, 13), 9),
                    variation(fmpq(8, 17), 16),
                ],
            ),
            indent=2,
        )
    )
