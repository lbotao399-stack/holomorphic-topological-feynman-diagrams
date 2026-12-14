"""Exact full three-by-three trace cubature for the sphere triangle."""

from itertools import product
from math import factorial
import json
import sympy as s


def quadrature():
    points = [(i, j) for i in range(5) for j in range(5 - i)]
    vandermonde = s.Matrix(
        [
            [(s.Rational(i, 4) ** a) * (s.Rational(j, 4) ** b) for i, j in points]
            for a, b in points
        ]
    )
    rhs = s.Matrix(
        [
            s.Rational(2 * factorial(a) * factorial(b), factorial(a + b + 2))
            for a, b in points
        ]
    )
    weights = vandermonde.inv() * rhs
    return [(s.Matrix([x, y, 4 - x - y]) / 4, w) for (x, y), w in zip(points, weights)]


def entry(x, order, labels):
    k = s.Matrix([[1, 0, 0], [0, 1, 0], [-1, -1, 0]]).extract(order, range(3))
    U = s.eye(3).extract([labels[i] for i in order], range(3))
    q = s.Matrix.vstack(k[1, :] + k[2, :], k[2, :], s.zeros(1, 3))
    V = q - s.ones(3, 1) * x.T * q
    # Use the covariance formula before simplifying the area term.
    # D_{a,i}/(4 x_i)=(delta_{a,i}-x_a)/2 also on zero-time faces.
    p = 2 * s.diag(*x) * V
    D = s.Matrix.vstack(
        *[
            (p[0, :] * (int(i == 1) - x[1]) - p[1, :] * (int(i == 0) - x[0]) - p[i, :])
            / 2
            for i in range(3)
        ]
    )

    def mat(w, v):
        return s.eye(3) * w.dot(v) - w.T * v

    L = [mat(V[i, :], U[i, :]) for i in range(3)]
    Y = [mat(D[i, :], U[i, :]) for i in range(3)]
    trace_area = sum((Y[i] * L[(i + 1) % 3] * L[(i + 2) % 3]).trace() for i in range(3))
    # At momenta e1,e2,-e1-e2 and exterior wedge dbar z1 dbar z2
    # the only additional exterior generator pair surviving has indices 33.
    correction = s.diag(1, 1, 0)
    trace_time = 2 * sum(
        x[i] * (L[i] * correction * L[(i + 1) % 3] * L[(i + 2) % 3]).trace()
        for i in range(3)
    )
    v_open = [(V[i, :] + k[i, :] / 2).dot(U[i, :]) for i in range(3)]
    trace_open = sum(
        D[i, :].dot(U[i, :]) * v_open[(i + 1) % 3] * v_open[(i + 2) % 3]
        for i in range(3)
    )
    return s.Matrix([trace_open, trace_area, trace_time])


def exterior():
    c = [s.zeros(8) for i in range(3)]
    for k in range(8):
        for i in range(3):
            if not (k >> i) & 1:
                c[i][k + 2**i, k] = (-1) ** ((k % (2**i)).bit_count())
    number = sum((a * a.T for a in c), s.zeros(8))
    for a in c:
        assert a.T * number + (3 * s.eye(8) - number) * a.T == 4 * a.T
    return len(c)


def main():
    weights = quadrature()
    rows = {}
    for lab in product(range(2), repeat=3):
        value = s.zeros(3, 1)
        for order in [(0, 1, 2), (0, 2, 1)]:
            for x, w in weights:
                value += w * entry(x, order, lab) / 2
        k = s.Matrix([[1, 0, 0], [0, 1, 0], [-1, -1, 0]])
        t0, t1, t2 = [
            s.prod(k[(i + d) % 3, lab[i]] for i in range(3)) for d in range(3)
        ]
        op, area, timing = value
        assert op == -t0 / 72 - (t1 + t2) / 45
        assert area + timing == 2 * t0 / 9 - 2 * (t1 + t2) / 45
        assert 28 * op + area + timing == -t0 / 6 - 2 * (t1 + t2) / 3
        rows["".join(str(i + 1) for i in lab)] = list(
            map(str, [op, area, timing, area + timing])
        )
    return dict(connection=exterior(), points=len(weights), open_area_time_closed=rows)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
