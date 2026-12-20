"""Massive CP3 singlet photon. Rational field equations, two norm calculations, Page phase."""

from sympy import QQ, I, cancel, expand_complex, factor, im, pi, re, rem, symbols
from sympy.polys.fields import field


def background():
    # z = i psi_1. After extracting explicit factors of i each rational
    # coefficient lives in QQ(y,z); conjugation sends z to -z.
    F, y, z = field("y,z", QQ)

    def bar(f):
        def sub(t):
            return F(t.compose(z.to_poly(), (-z).to_poly()))

        return sub(f.numer) / sub(f.denom)

    def real(f):
        return (f + bar(f)) / 2

    def sq(f):
        return f * bar(f)

    s = -z * z / 3
    R = 1 - s * y * y
    q = 3 - s * (1 + 2 * y * y)
    D = 3 - s * (1 + y * y + y**4)
    C = -(1 - y * y) * q / D
    b2 = D / (3 * R)
    P = (1 - y * y) ** 2 * q / 3
    w1 = 2 * (1 + y) * R / (1 + s * (y + y**2 + y**3))
    w2 = 2 * (1 - y) * R / (1 + s * (-y + y**2 - y**3))
    V = w1 * w2 * b2 / 16
    # AJTZ (5.12), (A.12). Third area is Z = -dy wedge xi/2.
    a = -(2 * C + w1) / (4 * y)
    b = (2 * C + w2) / (4 * y)
    d = -(1 + C) * (3 + 2 * C / w1 + 2 * C / w2) / y**2
    G = b2 * w1 * w2 * (1 + 2 * C / w1 + 2 * C / w2) / 16
    H = -y * w1 * (3 + 2 * C / w2) / 4
    J = y * w2 * (3 + 2 * C / w1) / 4
    K = 3 * w1 * w2 / 16
    # Diagonal and complementary sphere coefficients of the Page background.
    assert not (G + a * b / z**2).diff(y) + (H + a * d / z**2 - J - b * d / z**2) / 2
    assert (1 + 3 * s * y**4 + C) / (1 + C) * w1 * w2 / 16 == (1 - y * y) * R / 4

    return (
        F,
        y,
        z,
        bar,
        real,
        sq,
        s,
        R,
        q,
        D,
        C,
        b2,
        P,
        w1,
        w2,
        V,
        a,
        b,
        d,
        G,
        H,
        J,
        K,
    )


def mode():
    F, y, z, bar, real, sq, s, R, _, D, _, b2, P, w1, w2, V, a, b, d, G, H, J, K = (
        background()
    )
    A = (1 - s) / (1 + z)
    X = A * y * (z / R + 3 / D)
    U = 2 * A / R
    x1 = 1 + X
    x2 = 1 - X
    x3 = 2 * X.diff(y)
    r1 = x1 + a * U
    r2 = x2 + b * U
    r3 = x3 + d * U
    assert not x1.diff(y) - x3 / 2 and not x2.diff(y) + x3 / 2
    for pole, collapse, w in [(1, r2, w2), (-1, r1, w1)]:
        assert X.subs(y, pole) == pole
        assert not collapse.subs(y, pole)
        assert not (4 * collapse / w - r3).subs(y, pole)
    # Page four-form / i. Quotients of sphere volumes include both radii.
    M12 = V * r3 - (a * x2 + b * x1) / z + z * U * G
    M13 = w1 / w2 * r2 - (a * x3 + d * x1) / z + z * U * H
    M23 = w2 / w1 * r1 - (b * x3 + d * x2) / z + z * U * J
    assert not M12.diff(y) + (M13 - M23) / 2
    assert not M12.subs(y, 1) and not M12.subs(y, -1)
    print("Pole regularity, Page two- and four-form closure passed")
    # B equation: RR source / i and dilaton-weighted flux.
    T = V * r3 * d + w1 / w2 * r2 * b + w2 / w1 * r1 * a
    source = -z * (U * K + r1 * J + r2 * H + r3 * G) - T + z * z * V * U
    flux = P * U.diff(y) / (4 * b2)
    assert source and flux.diff(y)
    assert not flux.diff(y) + source
    print("External B equation passed with nonzero source")

    prim = (
        2
        * y
        / (3 * D)
        * (
            (2 * z**4 + z**3 + 15 * z**2 + 18 * z + 18) / (z * (z + 1))
            + y * y * z * (z + 3)
            + y**4 * z**2
        )
    )
    assert prim.diff(y) == M13 + M23
    integral = prim.subs(y, 1) - prim.subs(y, -1)
    assert integral == 8 * (2 * z**2 + 3 * z + 3) / (3 * z * (z + 1))
    print("Magnetic period / (4 pi^2 i) =", integral)

    # Direct 10D stress tensor. The radial integrand includes the NS gradient.
    rr = V * (-z * z * sq(U) + sq(r3)) + w2 / w1 * sq(r1) + w1 / w2 * sq(r2)
    ns = P / (4 * b2) * sq(U.diff(y))
    pairing = real(x1 * bar(M23) + x2 * bar(M13) + x3 * bar(M12))
    assert rr + ns == pairing + real(bar(U) * flux).diff(y)
    total = real(prim + 2 * bar(X) * M12 + bar(U) * flux)
    assert total.diff(y) == rr + ns
    norm = total.subs(y, 1) - total.subs(y, -1)
    assert norm == real(integral) == 16 * z * z / (3 * (z * z - 1))
    assert ns
    print("RR plus NS stress agrees pointwise up to a derivative and after integration")
    print("Kinetic norm / (32 pi^3) =", norm)

    # Spin-two source with the physical amplitude of contact.md.
    mu = (1 - y * y) * R

    def lap(h):
        return -(P * h.diff(y)).diff(y) / mu

    source = -((1 - s) ** 2) * (rr + ns) / (4 * z * z * mu)
    assert source == (1 - s) ** 2 * (lap(1 / R) + 4 / R) / (4 * (1 + 3 * s))
    assert lap(y * y) == F(28) * y * y / 3 - 2 * (1 + s) / (3 * s) + 2 * (
        1 - s
    ) ** 2 / (3 * s * R)
    assert source == 3 * s * (
        lap(lap(y * y)) - F(16) * lap(y * y) / 3 - F(112) * y * y / 3
    ) / (8 * (1 + 3 * s)) + (1 + s) / (1 + 3 * s)
    print(
        "Signed relative stress equals the quadratic spin-two operator on y squared plus a constant"
    )


def equal(x, y=0):
    assert cancel(x - y) == 0, factor(x - y)


def normalization():
    p, L, alpha, ls = symbols("p L alpha l_s", real=True, nonzero=True)
    s = p * p / 3
    n0 = -2 * pi * ls * p / (L * alpha)
    k2 = 16 * pi**2 * n0**2 * (L / (2 * pi * ls)) ** 4 * (1 - s) / p**2
    amplitude = (1 - s) / (2 * p)
    el = 8 * pi
    period = (
        4
        * pi**2
        * I
        * 8
        * (2 * (I * p) ** 2 + 3 * I * p + 3)
        / (3 * I * p * (I * p + 1))
    )
    mag = im(expand_complex(period))
    equal(mag, 64 * pi * pi * p * p / (3 * (1 + p * p)))
    d2 = L**3 * amplitude * el / (alpha * (2 * pi) ** 2 * ls**3)
    d4 = L**5 * amplitude * mag / (alpha * (2 * pi) ** 4 * ls**5)
    equal(d2, -k2 / (2 * n0))
    invg = amplitude**2 * (L / ls) ** 8 * el * mag / ((2 * pi) ** 7 * alpha**2)
    equal(d2 * d4, 2 * pi * invg)
    sphere = 2 * (L / ls) ** 8 * (5 - s) / (15 * pi * pi * alpha**2)
    equal(4 * pi * pi * invg / sphere, 10 * (1 - s) ** 2 / ((5 - s) * (1 + 3 * s)))
    equal(re(expand_complex(period)) / mag, (3 + p * p) / (2 * p**3))
    print(
        "D2 electric charge, D4 magnetic pairing and the normalized v response passed"
    )


def phase():
    Y, k, h, x = symbols("Y k h x", positive=True)
    N = (4 * Y**3 - 3 * k * k * Y - k**3) / (3 * h**2)
    z = pi * (x + I * (Y - k)) / h
    u = Y - I * x
    # Re-evaluate the continued Hessian from the Fermi gas.
    gas = k * k * z**3 / (12 * pi * pi) * (1 + 3 * k / u)
    p = -x / Y
    period = (3 + p * p - 3 * (k / Y) * (1 + p * p)) / (2 * p**3)
    difference = expand_complex(gas)
    num, den = cancel(
        im(difference) + re(difference) * period - pi * N * k * k / (2 * h)
    ).as_numer_denom()
    radical = x * x - 3 * (Y * Y - k * k)
    assert rem(den, radical, x) != 0 and rem(num, radical, x) == 0
    # Exact shift of the original Chern-Simons Gaussian, before the scaling limit.
    l, m, v = symbols("l m v")
    left = l - I * pi * v * k / h
    right = m - I * pi * v * (k + h) / h
    equal(left - right - I * pi * v, l - m)
    change = I * ((k + h) * (left**2 - l * l) - k * (right**2 - m * m)) / (4 * pi)
    equal(
        change,
        v * k * (k + h) * (l - m) / (2 * h) + I * pi * v * v * k * (k + h) / (4 * h),
    )
    print(
        "Shifted Page period and complex saddle phase agree after the Chern-Simons shift"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    mode()
    normalization()
    phase()
