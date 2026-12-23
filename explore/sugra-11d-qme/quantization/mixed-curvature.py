"""Polynomial verification of the rotational curvature correction."""

import sympy as sp

x1, x2, u, y, z, epsilon, R = sp.symbols("x1 x2 u y z epsilon R")
x = x1, x2, u, y, z
q = (x1**2 + x2**2 + u**2) / 2
radius = q + z * y


def spatial(expr):
    return sp.expand(expr.subs(R, radius))


B = (10 * R**2 + 2 * z * y * R) / 3
C = -11 * R * y**2 / 3 - 2 * z * y**3 / 9
G = z**2 * R**2 + epsilon * u * B + epsilon**2 * C
V = tuple(
    map(
        spatial,
        [
            2 * z * R * x1 / 3,
            2 * z * R * x2 / 3,
            2 * z * R * u / 3 + epsilon * C.diff(y),
            -B,
            G.diff(R),
        ],
    )
)


def evaluate(expr):
    return sp.expand(sum(v * expr.diff(t) for t, v in zip(x, V)))


assert sp.expand(sum(v.diff(t) for t, v in zip(x, V))) == 0
print("divergence: zero")
for t in x:
    value = (
        V[4] * radius.diff(t)
        - evaluate(radius) * z.diff(t)
        + epsilon * (V[2] * y.diff(t) - V[3] * u.diff(t))
        - spatial(G).diff(t)
    )
    assert sp.expand(value) == sp.Rational(35, 9) * epsilon**2 * y**3 * z.diff(t)
print("contraction minus dG: (35/9) epsilon^2 y^3 dz")
curvature = []
for t in x:
    det = sp.Matrix([sp.diff(f, v) for f in (t, z, radius, u, y) for v in x])
    curvature.append(det.reshape(5, 5).det())
assert curvature in ([x2, -x1, 0, 0, 0], [-x2, x1, 0, 0, 0])
print("linear curvature / epsilon:", curvature)
