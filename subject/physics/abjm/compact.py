"""Compact magnetic selection from lattice duality and direct holonomy."""

from functools import lru_cache
from itertools import product
from math import gcd

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import smith_normal_form

from massive_index import pair


def torus(B, matter):
    # Two active directions, two partners, one spectator.
    K = zeros(5)
    K[:2, 3:] = B
    K[3:, :2] = B.T
    K[2:, 2:] = Matrix([[3, 1, -2], [1, -2, 3], [-2, 3, 4]])
    q = zeros(2, 5)
    q[:, 3:] = matter
    # Undo the adapted basis, also apply a matter level shift.
    U = eye(5)
    for i, j, a in ((1, 2, 3), (4, 1, -2), (3, 0, 1), (0, 4, -1), (2, 3, 1)):
        U[i, :] += a * U[j, :]
    assert abs(U.det()) == 1
    transformed = U.T * K * U
    Q = q * U
    inverse = transformed.inv()
    shifted = (transformed + Q.T * Matrix([[-2, 1], [1, 3]]) * Q).inv()
    assert Q * inverse * Q.T == zeros(2)
    assert inverse * Q.T == shifted * Q.T

    # Direct solutions of B theta = 0 in (Q/Z)^2, including a possible
    # ineffective subgroup. No test of divisibility in the construction.
    smith = smith_normal_form(B, domain=ZZ)
    moduli = [abs(int(smith[i, i])) for i in range(2)]
    denominator = max(moduli)
    elements = [
        Matrix(t)
        for t in product(range(denominator), repeat=2)
        if all(v % denominator == 0 for v in B * Matrix(t))
    ]
    assert len(elements) == abs(B.det())
    kernel = sum(all(x % denominator == 0 for x in matter * t) for t in elements)
    kept = 0
    for coefficients in product(range(-8, 9), repeat=2):
        p = Matrix([coefficients]) * Q
        m = inverse * p.T
        allowed = all(v.is_integer for v in m)
        assert allowed == all(
            (Matrix([coefficients]) * matter * t)[0] % denominator == 0
            for t in elements
        )
        if allowed:
            assert Q * m == zeros(2, 1)
            assert K * U * m == q.T * Matrix(coefficients)
        kept += allowed
    print("Smith factors", moduli, "kernel", kernel, "invariants", kept, "of 289")
    return kernel


@lru_cache(None)
def P(j, degree):
    def mul(a, b):
        return [sum(a[i] * b[t - i] for i in range(t + 1)) for t in range(degree + 1)]

    f = [[1] + [0] * degree]
    for r in range(1, j + 1):
        u = f[-1].copy()
        for t in range(2 * r - 1, degree + 1):
            u[t] -= f[-1][t - (2 * r - 1)]
            if t >= 2 * r:
                u[t] += u[t - 2 * r]
        f.append(u)
    return tuple(
        map(sum, zip(*(mul(f[a], f[j - a]) for a in range(j + 1)), strict=True))
    )


def sector(n, d, degree):
    answer = [0] * (degree + 1)
    for s in range(1 + degree // (2 * d + 1)):
        offset = (2 * d + 1) * s
        for i, a in enumerate(P(n + s, degree)):
            for j, b in enumerate(P(s, degree)):
                if offset + i + j <= degree:
                    answer[offset + i + j] += a * b
    return answer


def magnetic():
    checks = 0
    order = 12
    for k, k2 in product((-3, -2, -1, 1, 2, 3), repeat=2):
        if k + k2 == 0:
            continue
        for n in (-2, -1, 1, 2):
            g = gcd(k, k2)
            m, r = -k2 * n // g, k * n // g
            gap = abs(m - r)
            p = k * m
            assert p == -k2 * r and gap > 0
            leading = 2 * gap + abs(p) * (2 * gap + 1)
            # Full product, retaining both orientations, up to the first
            # thirteen powers in x. The integer exponent here counts sqrt(x).
            series = {
                2 * gap + d: v
                for d, v in pair(gap, leading - 2 * gap + 2 * order)[p]
                if v
            }
            coefficients = sector(abs(p), gap, order)
            assert series == {
                leading + 2 * j: c for j, c in enumerate(coefficients) if c
            }
            assert {j: c for j, c in series.items() if j <= leading + 4} == {
                leading: abs(p) + 1,
                leading + 2: -2 * abs(p),
                leading + 4: 3 * abs(p) - 1,
            }
            checks += 1
    print("nonzero level sum, first thirteen index coefficients", checks, "sectors")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    assert torus(Matrix([[2, 1], [0, -3]]), eye(2)) == 1
    assert torus(Matrix([[4, 2], [-2, 2]]), Matrix([[2, 0], [0, 2]])) == 4
    assert torus(Matrix([[2, 2], [2, -4]]), Matrix([[1, 1], [1, -1]])) == 2
    magnetic()
