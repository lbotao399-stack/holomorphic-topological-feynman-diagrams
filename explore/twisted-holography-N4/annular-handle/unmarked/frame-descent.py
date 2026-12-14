"""Truncated determinant, elementary factors and affine splitting over Q."""

import json
from math import factorial, comb, lcm
from functools import cache
from hashlib import sha256
import sympy as s

x, y, z, t = s.symbols("x y z t")
variables = (x, y, z)


@cache
def basis(d):
    points = [(a, b) for a in range(d + 1) for b in range(d + 1 - a)]
    columns = []
    for i, j in points:
        columns.append([comb(d, a) * comb(d - a, b) * i**a * j**b for a, b in points])
    A = s.Matrix(columns).T
    return points, A.inv()


def polar(poly):
    terms = poly.terms()
    for d in sorted({sum(e) for e, value in terms if value}):
        points, inv = basis(d)
        source = [poly.nth(a, b, d - a - b) for a, b in points]
        for (i, j), value in zip(points, inv * s.Matrix(source)):
            if value:
                factor = s.Poly(i * x + j * y + z, *variables, domain=s.QQ) ** d
                yield (d, i, j, value), factor.mul_ground(value)


def split(P, N):
    k = P.rows
    D = max(s.Poly(v, *variables).total_degree() for v in P)
    n = k * N
    f = s.expand((s.eye(k) + t * (P - s.eye(k))).det())
    target = [s.Poly(f.coeff(t, j), *variables, domain=s.QQ) for j in range(n + 1)]
    current = [s.Poly(int(j == 0), *variables, domain=s.QQ) for j in range(n + 1)]
    proof = []
    counts = []
    for j in range(1, n + 1):
        diff = target[j] - current[j]
        assert diff.total_degree() <= j * D
        count = 0
        for (d, a, b, value), factor in polar(diff):
            proof.append([j, d, a, b, str(value)])
            count += max(1, d)
            for h in range(n, j - 1, -1):
                current[h] += current[h - j] * factor
        assert current[: j + 1] == target[: j + 1]
        assert count <= 1 + 3 * comb(j * D + 3, 4)
        counts.append(count)
    return dict(
        k=k,
        N=N,
        entry_degree=int(D),
        through=n,
        factors=counts,
        ramification=lcm(*(row[1] or 1 for row in proof)),
        digest=sha256(json.dumps(proof).encode()).hexdigest(),
    )


def split_roots(d):
    # ζ is a primitive d-th root. Verify the product modulo Φ_d.
    cyclo = s.Poly(s.cyclotomic_poly(d, x), x, domain=s.ZZ)
    values = [s.Poly(int(j == 0), x, domain=s.ZZ) for j in range(d + 1)]
    for i in range(d):
        a = s.Poly(x**i, x, domain=s.ZZ)
        for j in range(i + 1, 0, -1):
            values[j] = (values[j] - a * values[j - 1]).rem(cyclo)
    assert [v.as_expr() for v in values] == [1] + [0] * (d - 1) + [-1]


def elementary():
    E = lambda i, j, v: s.eye(3) + s.SparseMatrix(3, 3, {(i, j): v})
    assert E(0, 1, x) * E(1, 2, y) * E(0, 1, -x) * E(1, 2, -y) == E(0, 2, x * y)
    J = lambda u: E(0, 1, u) * E(1, 0, -1 / u) * E(0, 1, u)
    assert (J(x) * J(-s.Integer(1))).applyfunc(s.cancel) == s.diag(x, 1 / x, 1)


def canonical():
    # Signed cycle recursion after a diagonal specialization,
    # retaining the complete polynomial dependence on the scaling variable.
    records = []
    for n in range(1, 13):
        diag = [
            s.Poly((i + 1) ** 2 + (i**3 - 1) * x + i * x**2, x, domain=s.QQ)
            for i in range(n)
        ]
        values = [s.Poly(1, x, domain=s.QQ)]
        powers = [
            sum((p**j for p in diag), s.Poly(0, x, domain=s.QQ))
            for j in range(1, n + 1)
        ]
        for k in range(1, n + 1):
            q = sum(
                (
                    (-1) ** (j - 1) * values[k - j] * powers[j - 1]
                    for j in range(1, k + 1)
                ),
                s.Poly(0, x, domain=s.QQ),
            )
            values.append(q.mul_ground(s.Rational(1, k)))
        det = s.Poly(1, x, domain=s.QQ)
        for p in diag:
            det *= p
        assert values[-1] == det
        records.append([n, str(det.eval(2))])
    return records


if __name__ == "__main__":
    elementary()
    for d in range(1, 17):
        split_roots(d)
    tests = [
        (s.Matrix([[1 + x * x + y * z]]), 3),
        (s.Matrix([[x * x + x * y + z, 1 + x * z], [y * y + z * z, x * y + y + z]]), 2),
        (s.eye(3) + s.Matrix([[x, y, z], [z, x, y], [y, z, x]]), 2),
        (s.Matrix([[1, x], [y, 1 + z]]), 4),
    ]
    print(
        json.dumps(
            dict(
                root_tests=16,
                scalar_checks=canonical(),
                truncated=[split(*v) for v in tests],
            ),
            indent=2,
        )
    )
