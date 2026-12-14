"""The heat triangle via parallel transport matrices and Gaussian moments."""

import itertools as it
import json

import numpy as np
import sympy as s


def test_exterior(z1, z2):
    # Treat barred coordinates as independent (real evaluation of a polynomial).
    z = np.array([[0, 0, 0], z1, z2], dtype=np.int64)
    delta = np.roll(z, -1, axis=0) - z
    bars = np.array([[0, 0, 0], [2, 0, -1], [-1, 3, 2]], dtype=np.int64)
    d = np.roll(bars, -1, axis=0) - bars
    phi2 = d[0] @ delta[1] - d[1] @ delta[0]
    E = np.zeros((3, 8, 8), dtype=np.int64)
    I = np.eye(8, dtype=np.int64)
    for j in range(3):
        for col in range(8):
            if not col >> j & 1:
                E[j, col | 1 << j, col] = (-1) ** ((col % (1 << j)).bit_count())

    def eps(v):
        return np.einsum("a,aij->ij", v, E)

    A, B, C = [eps(x).T for x in d]
    parity = np.array([(-1) ** j.bit_count() for j in range(8)])
    n = np.diag([j.bit_count() for j in range(8)])

    # Along z3 <- z1 the affine covector connection to quadratic order
    # is X=(z3+z1) (bar z1 - bar z3)^t/2 plus its scalar trace.
    # Use twice this correction, and also its three output derivatives.
    def mark(t):
        return (t @ d[2]) * n + eps(t) @ C

    L = np.einsum("ij,ij->i", z + np.roll(z, -1, axis=0), d)
    checks = 0
    for i, j in it.product(range(3), repeat=2):
        det = d[0, i] * d[1, j] - d[0, j] * d[1, i]
        for a, b in it.combinations_with_replacement(range(3), 2):
            slots = [I, I, I]
            slots[a] = slots[a] @ E[i]
            slots[b] = slots[b] @ E[j]
            # Auxiliary coefficient signs relative to the plain slot wedge.
            sign = (-1) ** ((3 + a + b) % 2)

            def tr(x, y, h):
                u, v, w = slots
                return sign * (parity @ (u @ x @ v @ y @ w @ h).diagonal())

            assert tr(A, B, I) == 0
            assert (
                L[0] * tr((n - I) @ A, B, I)
                + L[1] * tr(A, (n - I) @ B, I)
                + tr(A, B, mark(z[2] + z[0]))
            ) == phi2 * det
            for k, t in enumerate(np.eye(3, dtype=np.int64)):
                assert d[0, k] * tr((n - I) @ A, B, I) == -d[0, k] * det
                assert d[1, k] * tr(A, (n - I) @ B, I) == -d[1, k] * det
                assert tr(A, B, mark(t)) == -d[2, k] * det
            checks += 11
    return checks


def gaussian():
    x, y, z = s.symbols("x y z", positive=True)
    t = s.Matrix([x, y, z])
    T = sum(t)
    D = 2 * (s.diag(*t) - t * t.T / T)
    k, l = s.symbols("k l")
    momenta = s.Matrix([k, l, -k - l])
    p = D * s.Matrix([-k, -k - l, 0])
    assert s.cancel(D[:2, :2].det() - 4 * x * y * z / T) == 0
    # Gaussian derivative for multiplication by the oriented area.
    mat = s.Matrix([[D[1, 0], -D[0, 0]], [D[1, 1], -D[0, 1]]]) / 2
    assert mat.trace() == 0
    contributions = []
    for i in range(3):
        d = s.cancel((p[0] * D[1, i] - p[1] * D[0, i]) / (4 * t[i]) - p[i] / 2)
        cyc = (
            t[i] * t[i - 1] * momenta[i]
            - t[i] * t[(i + 1) % 3] * momenta[(i + 1) % 3]
            - t[i - 1] * t[(i + 1) % 3] * momenta[i - 1]
        ) / T
        assert s.cancel(d - cyc) == 0
        contributions.append(d.xreplace({k: momenta[-i], l: momenta[1 - i]}))
    total = 2 * (x * y + y * z + z * x) * k / T
    assert s.cancel(sum(contributions) - total) == 0
    weight = s.cancel((total * D[:2, :2].det() / (x * y * 8 * T**3 * k)).subs(z, 1))
    assert s.cancel(weight - (x + y + x * y) / (1 + x + y) ** 5) == 0
    Y = x + y + 1
    anti = -(1 + y) / (3 * Y**3) + (1 + y + y**2) / (4 * Y**4)
    assert s.cancel(anti.diff(x) - weight) == 0
    last = s.apart(anti.subs(x, 1) - anti.subs(x, 0), y)
    value = s.integrate(last, (y, 0, 1))
    assert value == s.Rational(1, 24)
    return dict(
        weight=str(s.factor(weight)),
        last=str(last),
        ordered=str(value),
        ordinary_forms=str(-value / 4),
        with_vertex_and_divisor=str(-value / 8),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                matrices=sum(
                    test_exterior(a, b)
                    for a, b in [([1, -1, 2], [2, 0, 4]), ([0, 3, 1], [1, 1, 3])]
                ),
                gaussian=gaussian(),
            ),
            indent=2,
            sort_keys=True,
        )
    )
