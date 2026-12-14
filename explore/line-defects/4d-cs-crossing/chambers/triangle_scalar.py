"""Graph 1 in the d channel. Rational transformations and exact Fourier moments."""

import json
import sympy as S
from triangle import numerator


def check():
    checks = []

    def zero(expr):
        assert S.cancel(expr) == 0
        checks.append(1)

    sha, (X, H, Y, V) = numerator(1)
    a, b, c, d, e, f, g, h, z, x, y, u, v, k, r, t, n, l = S.symbols(
        "a b c d e f g h z x y u v k r t n ell"
    )
    zero(X - f - g - h)
    reduced = (V / (-768)).subs({a: 0, c: 1, e: z})
    P0 = reduced.subs(d, 0)
    P1 = reduced.expand().coeff(d, 1)
    H0 = (b + z) * X + g * (f + h)
    T = b * z * X + b * h * (f + g) + z * f * (g + h) + f * g * h
    p = a * c / (a + c)
    zero(H - H0.subs(z, e + p) - (a - p) * X)
    zero(Y - (a + c) * (T + d * H0).subs(z, e + p))
    zero(V + 768 * c * (a + c) * (P0 + d * P1).subs(z, e + p))

    # Triangle to star with independent translated resistances p,q.
    A, B, C, p, q, Z = S.symbols("A B C p q Z")
    R = A * B + A * C + B * C
    star = {f: R / B, g: R / C, h: R / A, b: q - A, z: p - B}
    F = 3 * H0 * P0 + 2 * T * P1
    jac = R**3 / (A * B * C) ** 2
    zero(S.Matrix([R / B, R / C, R / A]).jacobian([A, B, C]).det() - jac)
    zero((H0 / X).subs(star) - p - q)
    zero((T / X).subs(star) - p * q - C * (p + q))
    G = S.factor((F / X**6).subs(star) * jac)
    U = 1 + Z * x
    V = 1 + Z * x**2
    L = Z * x * (1 - x)
    Q = (1 - r) / U
    values = {q: Q, p: 1 - Q, A: Q * a, B: Q * Z * x, C: Q * Z * (1 - x) / U}
    zero((p - B).subs(values) - r)
    zero((p * q + C).subs(values) - Q * (r + Z) / U)
    zero(
        S.Matrix([1 - Q, Q * Z * (1 - x) / U]).jacobian([x, Z]).det() - Q**2 * Z / U**2
    )
    N = S.Poly(S.cancel(G.subs(values) * Z * (a * V + L)), a)
    n2, n1, n0 = N.all_coeffs()
    D = S.factor(N.eval(-L / V) / V)
    M = S.cancel((n1 + n2 * (S.Rational(1, 2) - L / V)) / V)
    # One integration by parts at both endpoints of x.
    pr = (
        -6 * r**2
        - 15 * r * Z
        + 3 * r
        + 6
        + (9 * r**2 + 24 * r * Z - 3 * r) * x
        + (-4 * r**2 - 10 * r * Z - 2 * r - 5 * Z + 9) * Z * x * x
        + (7 * r**2 + 16 * r * Z - r + 8 * Z) * Z * x**3
    ) / (2 * V**2)
    delta = (
        3 * (2 * r**2 * Z + 3 * r**2 + 5 * r * Z**2 + 6 * r * Z - r - Z) / (2 * (Z + 1))
    )
    W = pr - pr.subs(x, 0) - x * delta
    zero(W.subs(x, 1))
    aa = 4 * r**2 + 2 * r + 9
    bb = 10 * r + 5
    cc = 3 * r * (5 * r + 1) / 2
    dd = 12 * r - 3
    zero(
        D
        - S.diff(pr, x)
        - 3 * (1 - r) * Z / U
        - ((aa + bb * Z - 6 * (1 - r)) * Z * x + cc + dd * Z) / V
    )
    aux = (1 - r) * (3 + (2 * r + 5 * Z) * x) / (2 * V)
    mult = 3 * (2 * r**2 + 5 * r * Z + r + 2) / 2
    zero(
        M
        - W * (Z / U - 1 / x + 1 / (1 - x))
        - S.diff(aux, x)
        + delta
        - (mult - delta * (1 + Z) / Z) * Z / U
    )
    zero(aux.subs(x, 1) - aux.subs(x, 0) - (1 - r) * (r + Z) / (1 + Z))
    # Both primitives in Z, stripped of square roots.
    H = Z + r
    G1 = -2 * ((aa - r * bb) / 3 + bb * H)
    F1 = 2 * (cc * H + (dd * r - cc) * Z / 3) / r**2
    zero(H * S.diff(G1, Z) - 3 * G1 / 2 - aa - bb * Z)
    zero(H * (Z * S.diff(F1, Z) + F1 / 2) - 3 * Z * F1 / 2 - cc - dd * Z)
    zero((1 - r) / (1 + Z) / H - 1 / H + 1 / (1 + Z))
    zero(
        -delta / H**2
        + (G1 + F1) / (2 * H * (1 + Z))
        - 9 * r**2 / (2 * H**2)
        + 19 * r / (2 * H)
        + 4 * (2 * r - 1) / (1 + Z)
    )
    zero(
        mult / H**2
        - G1 / (2 * H * Z)
        - 3 * (1 - r) * (3 * r + 2) / (2 * H**2)
        - (19 * r**2 + 2 * r - 6) / (2 * r * H)
        - (8 * r**2 + 4 * r + 3) / (r * Z)
    )
    return dict(numerator=sha, identities=len(checks), pi2_d=fourier())


def fourier():
    t, p, z, q, L, K = S.symbols("t p z q L K", real=True)
    i = S.I
    c = (q + 1 / q) / 2
    s = (q - 1 / q) / (2 * i)
    r = (1 + c) / 2
    v2 = 1 - r
    uv = s / 2
    M = p**2 - t**2
    J = M - t * r / uv
    initial = J * (
        v2
        * (
            6
            - 32 * r * L
            + 2 * (16 * r - 1 - 6 / r) * t * r / uv
            + 2 * (8 * r + 4 + 3 / r) * M
        )
        - 8 * c * uv * K
    )
    primitive = (
        (M / 2 + S.Rational(3, 16)) * (2 * c * c - 1)
        + t**2
        + c
        + 2 * t * s
        + 3 * t * s * c / 2
    )

    def deriv(f):
        return S.diff(f, t) + 2 * i * q * S.diff(f, q) + 2 * L * S.diff(f, K)

    # Integrate the secant square, K, and the remaining tangent by parts.
    final = S.cancel(
        initial - deriv(6 * M**2 * uv / r + K * primitive) - 6 * t * M * uv / r
    )
    assert K not in final.free_symbols

    def moment(j, n, log):
        if not log:
            if not n:
                return p ** (j + 1) / (j + 1)
            if j == 0:
                return 0
            return (p**j * (-1) ** n - j * moment(j - 1, n, False)) / (2 * i * n)
        if not n:
            return {0: 0, 2: -p * z / 2}[j]
        # Regular coefficients beside -1/(s-n) before multiplying
        # by sin(pi*s)/(4*s), through the first power.
        a = -S.harmonic(n) - S.harmonic(n - 1)
        b = S.harmonic(n, 2) + S.harmonic(n - 1, 2)
        u = S.symbols("u")
        jet = (
            (-1) ** n
            * (2 * p - 4 * p**3 * u**2 / 3)
            * (-1 + a * u + b * u**2)
            * (1 - u / n + u**2 / n**2)
            / (4 * n)
        )
        return S.diff(jet, u, j).subs(u, 0) / (2 * i) ** j

    def integral(poly, log):
        value = 0
        for (j, m), coeff in S.Poly(S.cancel(q * q * poly), t, q).terms():
            n = m - 2
            assert abs(n) <= 2 and (
                (j % 2 == 0 and coeff.is_real) or (j % 2 == 1 and (coeff * i).is_real)
            )
            v = moment(j, abs(n), log)
            value += coeff * (v if n >= 0 else S.conjugate(v))
        return S.expand(value)

    plain = integral(final.subs(L, 0), False)
    weighted = integral(final.diff(L), True)
    assert S.expand(plain - 7 * p**3 / 3 + 11 * p / 4) == 0
    assert S.expand(weighted + p * z + p**3 / 2 - 15 * p / 16) == 0
    result = S.expand(-2 * (plain + weighted + 9 * p * z) / (2 * p * 11520))
    return [
        str(result.subs({p: 0, z: 0})),
        str(result.coeff(z)),
        str(result.coeff(p, 2) / 4),
    ]


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
