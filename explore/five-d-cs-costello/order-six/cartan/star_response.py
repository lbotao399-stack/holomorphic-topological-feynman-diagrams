"""Four-arm response equations and an exact six-variable expansion."""

from collections import defaultdict
from functools import cache
from hashlib import sha256
from math import factorial, prod
import json
from flint import fmpq as Q, fmpq_mpoly_ctx
import sympy as S


def symbolic():
    a, b, c, f, p, d = S.symbols("a b c f p d")
    x, y, T, z, w = S.symbols("x y T z w")
    U = S.Matrix([[a + f, p + f, d + f], [p + f, b + f, f], [d + f, f, c + f]])
    R = S.Matrix([[x + T + w, T + w, w], [T + w, y + T + w, w], [w, w, z + w]])
    G = U + R
    X, Y, W, Z, F = a - p + x, b - p + y, p + T, c + z, f + w
    assert G == S.Matrix(
        [[X + W + F, W + F, d + F], [W + F, Y + W + F, F], [d + F, F, Z + F]]
    )
    # Gram matrix of three independent momenta.
    z1, z2, z3, z4, s, t = S.symbols("z1 z2 z3 z4 s t")
    u = (z4 - z1 - z2 - z3) / 2 - s - t
    K = S.Matrix([[z1, s, t], [s, z2, u], [t, u, z3]])
    h = K * S.ones(3, 1)
    l = S.Matrix([h[2] - h[1], h[0] - h[2], h[1] - h[0]])
    assert S.expand(sum(l)) == S.expand((l.T * h)[0]) == 0
    assert S.expand(l[1] - 2 * s - t) == (3 * z1 + z2 - z3 - z4) / 2
    assert S.expand(l[2] + s + 2 * t) == (-3 * z1 + z2 - z3 + z4) / 2
    L = S.diag(*l)
    V = L * K + K * L
    assert S.expand(sum(V)) == 0
    E = (U * K).trace()
    assert S.expand(E) == a * z1 + b * z2 + c * z3 + f * z4 + 2 * p * s + 2 * d * t
    assert (
        S.expand(
            (U * V).trace() / 2
            - (
                a * z1 * l[0]
                + b * z2 * l[1]
                + c * z3 * l[2]
                - p * s * l[2]
                - d * t * l[1]
            )
        )
        == 0
    )
    # Delete one denominator and vary all four external legs in turn.
    Gram = K.row_join(-h).col_join((-h.T).row_join(S.Matrix([[z4]])))
    for i in range(4):
        r = [S.diff(Gram[i, j], s) for j in range(4) if j != i]
        q = [S.diff(Gram[i, j], t) for j in range(4) if j != i]
        assert S.Matrix([r, q]).rank() == 2


# Coefficients in 1, sqrt(2) atan(1/sqrt(2)), and the square integral I(0,0,1).
def add(*terms):
    return tuple(sum(c * v[i] for c, v in terms) for i in range(3))


unit = (Q(1), Q(0), Q(0))
theta = (Q(0), Q(1), Q(0))
square = (Q(0), Q(0), Q(1))


@cache
def edge(m, b):
    if b == 0:
        return add((Q(1, 2 * m + 1), unit))
    if m:
        return add((1, edge(m - 1, b - 1)), (-2, edge(m - 1, b)))
    if b == 1:
        return add((Q(1, 2), theta))
    return add(
        (Q(3) ** (1 - b) / (4 * b - 4), unit), (Q(2 * b - 3, 4 * b - 4), edge(0, b - 1))
    )


@cache
def face(m, n, b):
    if m > n:
        return face(n, m, b)
    if b > 1:
        c = b - 1
        return add(
            (Q(1, 2 * c), edge(m, c)),
            (Q(1, 2 * c), edge(n, c)),
            (Q(c - 1 - m - n, c), face(m, n, c)),
        )
    if m:
        return add(
            (Q(1, (2 * m - 1) * (2 * n + 1)), unit),
            (-1, face(m - 1, n, 1)),
            (-1, face(m - 1, n + 1, 1)),
        )
    if n:
        return add(
            (Q(1, 2 * n), theta),
            (Q(1, 2 * n), edge(n, 1)),
            (Q(1 - 2 * n, 2 * n), face(0, n - 1, 1)),
        )
    return square


@cache
def moment(k, powers, b):
    q = Q(15, 2) + k
    m = [6 + k - i for i in powers]
    c = (
        8
        * factorial(b)
        / prod(q - j for j in range(1, b + 2))
        / (2 * sum(m) + 3 - 2 * (b + 1))
    )
    return add(*[(c, face(m[i - 1], m[i - 2], b + 1)) for i in range(3)])


def jet(degree):
    ring = fmpq_mpoly_ctx.get(["u", "v", "w", "j", "a", "b", "c", "f", "p", "d"])
    u, v, w, j, a, b, c, f, p, d = ring.gens()
    A, B, C = u + a, v + b, w + c
    D = (
        A * B * C
        - p**2 * C
        - d**2 * B
        + (j + f) * (A * B + A * C + B * C - 2 * p * C - 2 * d * B - (p - d) ** 2)
    )
    D0 = u * v * w + j * (u * v + u * w + v * w)
    # Expansion around a=b=c=f=p=d=0, corresponding to H=I.
    J = defaultdict(lambda: [Q(0), Q(0), Q(0)])
    factor = Q(1)
    P = ring.constant(1)
    for k in range(degree + 1):
        for key, z in P.to_dict().items():
            val = tuple(map(int, key))
            if sum(val[4:]) > degree:
                continue
            row = J[val[4:]]
            for i, vv in enumerate(moment(k, tuple(sorted(val[:3])), val[3])):
                row[i] += z * factor * vv
        if k < degree:
            factor *= (-Q(15, 2) - k) / (k + 1)
            P = ring.from_dict(
                {
                    a: b
                    for a, b in (P * (D - D0)).to_dict().items()
                    if sum(a[4:]) <= degree
                }
            )
    return J


def verify(F):
    a, b, c, f, p, d = F.context().gens()
    a, b, c = a + 1, b + 1, c + 1

    def S(z):
        return -z.derivative(4) / 2

    def T(z):
        return -z.derivative(5) / 2

    def A(z, i):
        return -z.derivative(i)

    def R2(z):
        return (3 * A(z, 0) + A(z, 1) - A(z, 2) - A(z, 3)) / 2

    def R3(z):
        return (-3 * A(z, 0) + A(z, 1) - A(z, 2) + A(z, 3)) / 2

    L1 = lambda z: T(z) - S(z) - A(z, 1) + A(z, 2)
    L2 = lambda z: 2 * S(z) + T(z) + R2(z)
    L3 = lambda z: -S(z) - 2 * T(z) + R3(z)
    R = -4 * (
        a * L1(A(F, 0))
        + b * L2(A(F, 1))
        + c * L3(A(F, 2))
        - p * S(R3(F))
        - d * T(R2(F))
    )
    L = sum(z * A(F, i) for i, z in enumerate((a, b, c, f)))
    nu = -Q(37, 2)
    G = R - L.derivative(4) + L.derivative(5)
    E = p * F.derivative(4) + d * F.derivative(5) - nu * F - L
    W = (
        p * F.derivative(4).derivative(4)
        + 2 * (p - d) * F.derivative(4).derivative(5)
        - d * F.derivative(5).derivative(5)
        - R
    )
    H = (
        p * (d - p) * F.derivative(4).derivative(4)
        + 13 * (d - 2 * p) * F.derivative(4)
        - Q(481, 4) * F
        - d * G / 3
        + (p - d) * L.derivative(4)
        - (nu - 1) * L / 3
    )

    def first(z):
        return min((sum(k) for k in z.to_dict()), default=100)

    return list(map(int, map(first, (E, W, H))))


def main():
    symbolic()
    n = 5
    J = jet(n)
    nums = fmpq_mpoly_ctx.get(["a", "b", "c", "f", "p", "d"])
    vals = []
    for i in range(3):
        F = nums.from_dict({k: v[i] for k, v in J.items()})
        tests = verify(F)
        assert all(a >= b for a, b in zip(tests, [n, n - 1, n]))
        vals.append(tests)
    val = J[(0,) * 6]
    assert tuple(val) == add((Q(48, 13 * 37), face(6, 6, 1)))
    for i in (4, 5):
        r = J[tuple(int(l == i) for l in range(6))]
        assert tuple(r) == add((Q(37, 6), val), (-Q(2, 13) ** 3 / 3, unit))
    raw = sorted((k, list(map(str, v))) for k, v in J.items())
    return dict(
        degree=n,
        terms=len(raw),
        sha256=sha256(json.dumps(raw).encode()).hexdigest(),
        first_unchecked=vals,
        center=list(map(str, val)),
        derivative=list(map(str, r)),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
