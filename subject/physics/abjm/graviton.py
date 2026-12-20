"""Spin-two separation on massive CP^3. Rational residuals and positive polynomials."""

from collections import Counter

from sympy import (
    Rational,
    Symbol,
    diff,
    factor,
    integrate,
    jacobi,
    solve,
    symbols,
)

from geometry import equal, profile


def radial():
    y, s, r = symbols("y s r")
    D, C, w1, w2, _, _ = profile(y, s)
    Q = 3 - s - 2 * s * y**2
    mu = (1 - y**2) * (1 - s * y**2)
    P = (1 - y**2) ** 2 * Q / 3
    a = P / mu
    equal(-C, (1 - y * y) * Q / D)
    equal(4 / w1, 2 / (1 + y) + 2 * s * y * (1 + y) / (1 - s * y * y))
    equal(4 / w2, 2 / (1 - y) - 2 * s * y * (1 - y) / (1 - s * y * y))
    equal(-1 / C, 1 / (1 - y * y) + s * y * y / Q)
    equal(a, -D * C / (3 * (1 - s * y**2)))
    equal(diff(P, y), -4 * y * mu)
    # Logarithmic derivative per absolute unit of circle charge.
    log = -y / (1 - y**2) + diff(Q, y) / (4 * Q)
    equal(a * log, -y)
    equal(-a * log**2 - 1 / C, 1)
    equal(-diff(P * log, y) / mu + 2 / w1 + 2 / w2, 3)
    # One radial node, then the first new flavour representation.
    equal(-diff(P, y) / mu - 2 * a * r * log, 2 * (r + 2) * y)
    phi = 1 + (1 - s) * y
    residual = (
        2 * (r + 2) * y * diff(phi, y) + 4 * (r + 2) * phi / w1 - 2 * (r + 2) * phi
    )
    equal(
        residual,
        2
        * (r + 2)
        * s
        * y
        * y
        * ((3 - s) * (1 + y) + (1 - s) * y * y)
        / ((1 + y) * (1 - s * y * y)),
    )
    equal(
        -diff(a, y),
        2 * y * (2 * (1 - s * y * y) ** 2 + (1 - s) ** 2) / (3 * (1 - s * y * y) ** 2),
    )
    print(
        "PPT warp, two charged harmonics, angular lower bound, radial derivative passed"
    )

    # Massless and conifold endpoint residuals for arbitrary spins and radial level.
    j1, j2, n, b = symbols("j1 j2 n b")
    ell = j1 + j2
    J = j1 * (j1 + 1) + j2 * (j2 + 1)
    q = r / 2
    pot = 4 * (j1 * (j1 + 1) - q**2) / w1 + 4 * (j2 * (j2 + 1) - q**2) / w2 - r**2 / C
    for t, log_w, grad, eig in [
        (
            0,
            j1 / (1 + y) - j2 / (1 - y),
            2 * (j2 - j1) + (2 * ell + 4) * y,
            (ell + n) * (ell + n + 3),
        ),
        (
            1,
            -b * y / (1 - y * y),
            Rational(2, 3) * (2 * b + 6) * y,
            Rational(2, 3) * (b + n) * (b + n + 5) - 2 * J + r**2 / 2,
        ),
    ]:
        e = 1 - Rational(1, 3) * t
        kin = e * (1 - y * y)
        equal(factor(a.subs(s, t)), kin)
        term = 4 * y - 2 * kin * log_w
        equal(term, grad)
        constant = (
            -kin * (diff(log_w, y) + log_w**2) + 4 * y * log_w + factor(pot.subs(s, t))
        )
        residual = constant + n * (e * (n - 1) + diff(grad, y)) - eig
        if t:
            equal(
                residual,
                Rational(2, 3) * (6 * J - 3 * r * r / 4 - b * (b + 4)) / (1 - y * y),
            )
        else:
            equal(residual)
    print("Endpoint Jacobi and Gegenbauer equations passed for symbolic j1, j2, r, n")

    # Neutral triplet. Potential times measure, linear in s.
    V = 4 * (1 - y) * (1 + s * (y + y * y + y**3))
    equal(mu * 8 / w1, V)

    def quotient(u):
        return factor(
            integrate(P * diff(u, y) ** 2 + V * u**2, (y, -1, 1))
            / integrate(mu * u * u, (y, -1, 1))
        )

    equal(quotient(1 - y * y), Rational(16, 3))
    equal(diff(quotient(1 + y), s).subs(s, 0), Rational(16, 7))
    equal(diff(y * (1 - y * y) ** 2, y), 5 * (1 - y * y) ** 2 - 4 * (1 - y * y))
    print("Triplet squared mass: endpoints 4 and 16/3, right derivative at 0 = 16/7")


def index():
    x, A, B = symbols("x A B")
    a, b = symbols("a b")
    product = 1
    for i in (-1, 1):
        for j in (-1, 1):
            product *= 1 - x * a**i * b**j
    determinant = (1 - x * x) ** 2 - x * (A - x * B) * (B - x * A)
    equal(product, determinant.subs({A: a + 1 / a, B: b + 1 / b}))

    # Weyl decomposition after removing spacetime derivatives.
    for n in range(1, 101):
        computed = Counter()
        for k, sign in ((n, 1), (n - 2, -1)):
            if k > 0:
                for i in (-k, k):
                    for j in (-k, k):
                        computed[i, j] += sign
        if n == 2:
            computed[0, 0] -= 2

        reduced = Counter()
        for u, v, sign in (
            (n, n, 1),
            (n, n - 2, -1),
            (n - 2, n, -1),
            (n - 4, n - 2, 1),
            (n - 2, n - 4, 1),
            (n - 4, n - 4, -1),
        ):
            for i in range(-u, u + 1, 2):
                for j in range(-v, v + 1, 2):
                    reduced[i, j] += sign
        if n == 2:
            reduced[0, 0] -= 1
        assert not any(
            reduced[k] != computed[k] for k in reduced.keys() | computed.keys()
        )
    print("Stable determinant and flavour characters through exponent 100 passed")


def overlaps():
    y, s = symbols("y s")

    def moment(r, d):
        return factor(
            integrate(
                (1 - y * y) ** (1 + r)
                * (1 - s * y * y)
                * (3 - s - 2 * s * y * y) ** (r // 2)
                * y**d,
                (y, -1, 1),
            )
        )

    ratio = factor(moment(2, 2) * moment(0, 0) / moment(2, 0) / moment(0, 2))
    h, t = symbols("h t")
    z = (1 - t) ** 2 * (1 - h * t)
    equal(
        z.subs({t: y**2, h: 2 * s / (3 - s)}),
        (1 - y * y) ** 2 * (3 - s - 2 * s * y * y) / (3 - s),
    )
    dlog = -diff(z, h) / (t * diff(z, t))
    equal(dlog, -(1 - t) / (2 + h - 3 * h * t))
    equal(diff(dlog, t), 2 * (1 - h) / (2 + h - 3 * h * t) ** 2)
    for r in range(0, 12, 2):
        mean = factor(moment(r, 2) / moment(r, 0))
        equal(mean.subs(s, 0), Rational(1, 2 * r + 5))
        equal(mean.subs(s, 1), Rational(1, 3 * r + 7))
    print("Monotone change of variable, endpoint moments r = 0,2,...,10 passed")
    u = Symbol("u")
    deriv = factor(diff(ratio, s).subs(s, 1 - u))
    equal(
        deriv,
        -168
        * u
        * (219 * u**3 + 1440 * u * u + 3360 * u + 2560)
        / (13 * (3 * u + 4) ** 2 * (17 * u * u + 120 * u + 160) ** 2),
    )
    print("Squared normalized cubic overlap", ratio)
    print("Endpoints", ratio.subs(s, 0), ratio.subs(s, 1), "strictly decreasing")


def moments():
    s, y, r, j, lam = symbols("s y r j lam")
    D = 1 - s * y * y
    Q = 3 - s - 2 * s * y * y
    kinetic = (1 - y * y) * Q / 3
    drift = 2 * (r + 2) * y
    # Logarithmic derivative of the divided weight.
    log = -(r + 1) * 2 * y / (1 - y * y) + r * diff(Q, y) / (2 * Q)
    equal(diff(kinetic, y) + kinetic * log, -drift * D)
    equal(-kinetic.subs(y**2, 1 / s), (1 - s) ** 2 / (3 * s))
    left = -kinetic * j * (j - 1) + D * (drift * y * j - lam * y * y)
    e0 = 2 * (r + 2) * j + j * (j - 1)
    e1 = 2 * (r + 2) * j + Rational(2, 3) * j * (j - 1)
    low = -(1 - s / 3) * j * (j - 1)
    mid = e0 - lam + s * j * (j - 1) / 3
    high = s * (lam - e1)
    equal(left, low + mid * y * y + high * y**4)
    d2, d4 = symbols("D2 D4")
    val = solve((s * d2 * low + mid * d2 + high * d4).subs(j, 2), d4)[0]
    equal(d2 - s * val, 2 * (1 - s) ** 2 * d2 / (3 * (lam - e1.subs(j, 2))))
    print(
        "Symmetry, exterior root, all three moment coefficients and cubic identity passed"
    )

    # At s = 1 evaluate D_2 directly for independent limiting polynomials.
    for charge in (0, 2, 4):
        power = 2 + 3 * charge // 2
        for n in range(2, 17, 2):
            poly = jacobi(n, power, power, y).as_poly(y)
            q = poly * (1 - y * y) ** (power - 1)
            for d in (2, 4):
                v = sum(Rational(2, ex + 1 + d) * coef for (ex,), coef in q.terms())
                assert v > 0
                if d == 2:
                    first = v
                elif n > 2:
                    equal(first, v)
                else:
                    assert first > v
    print("24 endpoint moment pairs: strict positivity and finite selection passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    radial()
    index()
    overlaps()
    moments()
