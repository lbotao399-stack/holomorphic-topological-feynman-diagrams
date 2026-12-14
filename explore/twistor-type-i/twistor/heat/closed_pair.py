"""Spectral and local checks for the two-sphere heat contraction."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial
import json

from sympy import Poly, Rational as Q, symbols, jacobi, diff, expand, prod

x = symbols("x")
y = 1 - x


def sector(p, q, v, w, j):
    # Interlace each U(3) type for Omega^(p,q).
    i = 0
    for k in range(max(0, q - p), min(3 - p, q) + 1):
        r, s, t = [j - 1 + int(d < k) + int(d < 3 - p + q - k) for d in range(3)]
        i += int(4 * j - v - w >= r >= v >= s >= w >= t >= 0)
    return i


def channel(m, i):
    a = m + 1
    if i == 0:
        return 1, 2 * (m + 2) * (m + 4), Q((m + 3) ** 2 * (m + 5), 3), 2
    if i == 1:
        return 0, 2 * (m + 1) * (m + 4), Q((m + 2) * (m + 3) * (2 * m + 5), 6), 1
    return 0, 2 * (m + 2) * (m + 3), Q((m + 1) * (m + 4) * (2 * m + 5), 6), 3


@lru_cache(None)
def poly(m, i):
    return Poly(jacobi(m, 4, channel(m, i)[0], 2 * x - 1), x)


def integral(P):
    return sum(c / (d + 1) for (d,), c in P.terms())


def spectral():
    rows = []
    for j in range(1, 15):
        for v in range(2 * j + 1):
            for w in range(v + 1):
                if 4 * j - v - w < v:
                    continue
                n = defaultdict(int)
                for p, q in product(range(4), repeat=2):
                    n[p, q] = (
                        sector(p, q, v, w, j)
                        - n[p - 1, q]
                        - n[p, q - 1]
                        - n[p - 1, q - 1]
                    )
                    assert n[p, q] >= 0
                for q in range(3):
                    k = {
                        (0, -1): (0, 0),
                        (0, 0): (1, 1),
                        (1, -1): (1, 2),
                        (1, 0): (2, 0),
                    }.get((v - j, w - j))
                    assert n[1, q] == int(k is not None and k[0] == q)
                    if not n[1, q]:
                        continue
                    i = k[1]
                    a, b, c = 4 * j - 2 * v - w, v - w, w
                    d = Q(
                        (a + 1)
                        * (b + 1)
                        * (c + 1)
                        * (a + b + 2)
                        * (b + c + 2)
                        * (a + b + c + 3),
                        12,
                    )
                    eig = Q(
                        3 * a * a
                        + 4 * b * b
                        + 3 * c * c
                        + 4 * a * b
                        + 2 * a * c
                        + 4 * b * c
                        + 12 * a
                        + 16 * b
                        + 12 * c,
                        4,
                    )
                    t, E, C, r = channel(j - 1 - int(q == 2), i)
                    assert E == eig
                    P = poly(j - 1 - int(q == 2), i)
                    weight = Poly(x**t * y**4, x)
                    h = integral(P * P * weight)
                    assert P.eval(1) == comb(j + 3 - int(q == 2), 4)
                    assert d == 3 * r * h * C * C == 24 * r * C * P.eval(1) / eig
                    assert C * h * eig == 8 * P.eval(1)
                    H = Poly(x**t * (1 if i != 2 else 1 - Q(2, 3) * y), x)
                    assert integral(P * H) == C * h
                    expected = Poly(
                        2 * x * y * P.diff().diff().as_expr()
                        + 2 * (t + 1 - (t + 6) * x) * P.diff().as_expr()
                        + (eig - channel(0, i)[1]) * P.as_expr(),
                        x,
                    )
                    assert expected.is_zero
                    rows.append([q, a, b, c, int(eig), int(d)])
    return rows


def simplex(i, j):
    return Q(6 * factorial(i) * factorial(j), factorial(i + j + 3))


@lru_cache(None)
def frame(a, b, c, d, e, f, g, h):
    # E[Z^ab bar Z^cd Y^ef bar Y^gh], integrate transverse Y first.
    if e + f != g + h or (a + e, b + f) != (c + g, d + h):
        return 0
    value = 0
    for k in range(min(e, g) + 1):
        n = k
        j = e - k
        l = g - k
        m = f - l
        if m < 0:
            continue
        weight = Q(
            2 * prod(factorial(t) for t in (e, f, g, h)),
            factorial(e + f + 2) * prod(factorial(t) for t in (n, j, l, m)),
        )
        # Integrate (1-p0)^n (1-p1)^m times the two off-diagonal powers.
        for u, v in product(range(n + 1), range(m + 1)):
            value += (
                weight
                * (-1) ** (u + v + j + l)
                * comb(n, u)
                * comb(m, v)
                * simplex(a + j + u, b + l + v)
            )
    return value


def probe():
    Z0, Z1, A0, A1, Y0, Y1, B0, B1, c, s = symbols("Z0 Z1 A0 A1 Y0 Y1 B0 B1 c s")

    def r(Z, T, A, B, X, Y):
        u = Z * A
        v = T * B
        return 2 * u * v * (v * Z * X + u * T * Y) * (Z * X - T * Y)

    p = r(Z0, Z1, A0, A1, B0, B1)
    q = r(
        c * Z0 + s * Y0,
        c * Z1 + s * Y1,
        c * A0 + s * B0,
        c * A1 + s * B1,
        c * B0 - s * A0,
        c * B1 - s * A1,
    )
    C = 0
    n = 0
    for powers, e in Poly(p * q, Z0, Z1, A0, A1, Y0, Y1, B0, B1, c, s).terms():
        u, v = powers[-2:]
        value = frame(*powers[:-2])
        if not value:
            continue
        assert not (u % 2 or v % 2)
        C += value * e * x ** (u // 2) * y ** (v // 2)
        n += 1
    R, rem = Poly(C, x).div(Poly(y * y, x))
    assert rem.is_zero
    uncut = 4 * integral(R)
    a, b = symbols("a b")
    F = -8 * (a - b) * (a * b) ** 2
    energy = Poly(
        sum(
            ((i == j) * Q(1) - z) * w * diff(F, w) * diff(F, z)
            for i, w in enumerate((a, b))
            for j, z in enumerate((a, b))
        )
        - 4 * F**2,
        a,
        b,
    )
    ward = sum(coef * simplex(*powers) for powers, coef in energy.terms()) / 15
    assert ward == uncut and ward != 0
    # Coefficients of exp(-n L) in W(L,infinity), W(0,infinity; L,infinity).
    tails = defaultdict(lambda: [0, 0])
    for i, m in product(range(3), range(5)):
        t, E, A, r = channel(m, i)
        d = (-4, 1, 3)[i]
        H = 1 if i != 2 else 1 - Q(2, 3) * y
        if E <= 90:
            tails[E][1] += (
                3 * d * A * integral(poly(m, i) * Poly(x**t * y**2 * H, x) * R)
            )
        for l in range(5):
            _, E2, B, _ = channel(l, i)
            if E + E2 <= 90:
                tails[E + E2][0] += (
                    3
                    * d
                    * A
                    * B
                    * integral(poly(m, i) * poly(l, i) * Poly(x**t * y**6, x) * R)
                )
    return dict(
        paired_monomials=n,
        C=list(map(str, R.all_coeffs())),
        uncut=str(uncut),
        tails={
            k: [str(v[0]), str(v[1]), str(v[0] - 2 * v[1])]
            for k, v in sorted(tails.items())
        },
    )


def tensor():
    # Verify exact covariant Hessian cancellation for arbitrary independent pure holomorphic jets.
    u = symbols("u:3")
    t = symbols("t:3")
    b = symbols("b:3")

    def d(i, Y):
        return expand(t[i] * Y - u[i] * sum(w * diff(Y, w) for w in u))

    div = sum(t[i] * b[i] for i in range(3))
    dot = sum(u[i] * b[i] for i in range(3))
    D = div - 4 * dot
    for i in range(3):
        z = 0
        for j in range(3):
            H = expand(d(i, d(j, D)) + u[i] * d(j, D) + u[j] * d(i, D))
            assert (
                expand(
                    H
                    - t[i] * t[j] * (div - 4 * dot)
                    - (u[i] * t[j] + u[j] * t[i]) * div
                )
                == 0
            )
            z += diff(H, u[j])
        assert expand(z) == 0
    return 9


if __name__ == "__main__":
    print(
        json.dumps(dict(spectral=spectral(), tensor=tensor(), probe=probe()), indent=2)
    )
