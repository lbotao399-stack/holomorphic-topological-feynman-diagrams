"""Fubini-Study metric and two ordered amplitude families on the full twistor space."""

from fractions import Fraction
from math import factorial, prod
import json

from sympy import Matrix, cancel, diff, eye, expand, symbols, trace, zeros

I = range(3)
z, x, y = symbols("z x y")
zb, xb, yb = symbols("zb xb yb")
Z = Matrix([z, x, y])
Y = Matrix([zb, xb, yb])
s = 1 + Z.dot(Y)
m, b, r = symbols("m b r")
L = Y / s
g = L.jacobian(Y)
ginv = s * (eye(3) + Z * Y.T)


def check(x):
    if isinstance(x, Matrix):
        assert all(cancel(t) == 0 for t in x)
    else:
        assert cancel(x) == 0


def metric():
    check(ginv * g.T - eye(3))
    check(g.det() - 1 / s**4)
    for i in I:
        # Metric compatibility for every holomorphic Christoffel matrix.
        connection = -L[i] * eye(3) - eye(3)[:, i] * L.T
        check(g.diff(Z[i]) - connection.T * g)
    # Logarithmic derivatives of the source in both coordinate directions.
    d = Matrix([r / z, 0, 0]) - b * L
    db = Matrix([0, 0, b / yb]) - b * Z / s
    check(db.jacobian(Z) + b * g.T)
    v = (ginv * db).applyfunc(cancel)
    hess = 3 * b - d.dot(v)
    opened = 2 * (hess - 2 * L.dot(v))
    form = 2 * ((hess - L.dot(v)) * eye(3)[:, 0] - L * v[0])
    check(opened - 2 * b * (b + 1))
    check(form - 2 * b * (b + 2) * eye(3)[:, 0])
    return dict(
        open_rate=str(expand(cancel(opened))), closed_rate=str(expand(cancel(form[0])))
    )


def vertices():
    # Strip a common section X=z^m bar(y)^n/s^n before differentiating.
    p = Matrix([m / z, 0, 0])
    q = Matrix([0, 0, 1 / yb]) - Z / s
    check(2 * (m + 2) * q - (2 * m + 4) * q)
    check(
        2 * (p - (m + 2) * L)
        + Matrix([1 / z, 0, 0])
        - Matrix([(2 * m + 1) / z, 0, 0])
        + (2 * m + 4) * L
    )
    # For C_j use n=m+3 and strip X^2 from the disk.
    a = p - (m + 3) * L
    h = Matrix(symbols("h:3"))

    def disk(f, k):
        return z**2 * (f[0] * k[1] - f[1] * k[0]) / 2

    def jet(t):
        return t, Matrix([diff(t, i) for i in Z]) + a * t

    def scale(t, u):
        return u[0] * t[0], u[1] * t[0] + u[0] * t[1]

    for i, w in enumerate([z, x]):
        u, v = jet(1), jet(w)
        A = disk(u, v)
        check(A - z**2 * eye(3)[:, i] / 2)
        # One derivative at either slot and the derivative on the coefficient.
        for k in [(symbols("chi"), h)] + [
            ((m + 3) * q[j], Matrix([diff((m + 3) * q[j], i) for i in Z])) for j in I
        ]:
            check(disk(scale(u, k), v) + disk(u, scale(v, k)) - 2 * k[0] * A)
    check(
        2 * a
        + Matrix([2 / z, 0, 0])
        - Matrix([(2 * m + 2) / z, 0, 0])
        + (2 * m + 6) * L
    )
    # Gamma wedge d beta, divided by f^2.
    step = Matrix([(b - 4) / z, 0, 0]) - b * L
    wedge = Matrix.hstack(eye(3)[:, 1], step, eye(3)[:, 0]).det() / 4
    check(wedge + b * yb / (4 * s))

    def skew(i, j):
        X = zeros(8)
        X[i, j], X[j, i] = 1, -1
        return X

    a, c, d = skew(0, 1), skew(1, 2), skew(2, 3)
    assert trace((a * c - c * a) * (c * a - a * c)) == 2
    assert trace(a * a) * trace(d * d) == 4
    return dict(open_trace=2, closed_pair=4)


def curvature():
    def flat(f):
        return -2 * sum(diff(f, Z[i], Y[i]) for i in I)

    at = dict.fromkeys(list(Z) + list(Y), 0)
    u = flat(s**-2)
    assert u.subs(at) == 12
    v = flat(u).subs(at)
    assert v == 288
    return int((12**2 - v) / 2)


def beta(a, b):
    # Integral of t^a (1-t)^b on [0,1] by parts.
    x = Fraction(1, a + b + 1)
    for j in range(1, a + 1):
        x *= Fraction(j, j + b)
    return x


def volume(*indices):
    # Successive radial coordinates |w_i|^2/(1+sum |w|^2) among active coordinates.
    answer = 1
    for i in range(1, 4):
        answer *= beta(indices[i], sum(indices[:i]) + i - 1)
    assert answer == Fraction(
        prod(factorial(t) for t in indices), factorial(sum(indices) + 3)
    )
    return answer


def record(j):
    a = 2 * j + 4
    b = a + 2
    opened = 2 * volume(2, 3 * j + 2, 0, 3 * j + 6)
    closed = Fraction(b * b, 64) * volume(5, 2 * b - 8, 0, 2 * b + 1)
    return dict(
        m=j,
        open_rate=2 * a * (a + 1),
        open_pi3_over_lambda=str(opened),
        closed_rate=2 * b * (b + 2),
        closed=str(closed),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                spectral=metric(),
                color=vertices(),
                curvature=curvature(),
                tests=[record(i) for i in range(9)],
            ),
            indent=2,
        )
    )
