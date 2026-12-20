"""Paired trial charges. Exact Cauchy tests, packet bounds and crossover derivatives."""

from itertools import combinations
from math import prod

from sympy import (
    I,
    Matrix,
    Rational,
    cancel,
    cos,
    diff,
    expand_complex,
    factor,
    im,
    integrate,
    log,
    pi,
    re,
    rem,
    symbols,
)


def equal(a, b=0):
    assert cancel(a - b) == 0, factor(a - b)


def cauchy():
    def vector(u):
        return prod((a * a - b * b) / (a * b) for a, b in combinations(u, 2))

    for rank in range(1, 7):
        X = [Rational(2 * j + 3, j + 1) for j in range(rank)]
        Y = [Rational(j + 6, 2 * j + 1) for j in range(rank)]
        for L, R in ((1, 1), ((3 + 4 * I) / 5, (5 - 12 * I) / 13)):
            left = Matrix(
                [[cancel(L * x * y / (L * L * y * y + x * x)) for x in X] for y in Y]
            )
            right = Matrix(
                [[cancel(R * x * y / (R * R * x * x + y * y)) for y in Y] for x in X]
            )
            equal(left.det(method="domain-ge"), prod(left) * vector(X) * vector(Y))
            equal(right.det(method="domain-ge"), prod(right) * vector(X) * vector(Y))
    w, v, k = symbols("w v k", real=True)
    F = log(4 * k * cos(pi * (w + v) / 2) * cos(pi * (w - v) / 2))
    for t in (w, v):
        equal(-diff(F, t, 2).subs({w: 0, v: 0}), pi**2 / 2)
    print(
        "24 shifted and unshifted Cauchy determinants through rank 6, rank-one Hessian passed"
    )


def packets():
    Q, P, p, q, W, k, h, e, r, l = symbols("Q P p q W k h e r l")
    # First momentum tilt of a Gaussian density. Planck constant 2 pi.
    equal(
        -((P - p) ** 2) / (2 * W) + e * r * P,
        -((P - p - e * r * W) ** 2) / (2 * W) + e * r * p + e**2 * r * r * W / 2,
    )
    d = 1 - e * pi * h / (2 * W)
    equal(
        -W * (Q - q) ** 2 / (2 * pi**2) + e * h * Q**2 / (4 * pi),
        -W * d * (Q - q / d) ** 2 / (2 * pi**2) + e * h * q * q / (4 * pi * d),
    )
    # Differentiating the packet in position gives the final variance.
    phase = (
        -W * (Q - q) ** 2 / (4 * pi**2)
        + I * (p + e * r * W) * Q / (2 * pi)
        + (2 * I * k + e * h) * Q**2 / (8 * pi)
    )
    m = p + e * r * W + k * q / d
    centred = factor(-2 * pi * I * diff(phase, Q) - m)
    equal(centred, (k + I * W * d / pi) * (Q - q / d))
    V = W * d + k * k * pi * pi / (W * d)
    equal((k * k + W**2 * d**2 / pi**2) * pi**2 / (W * d), V)
    equal(
        -((P - m) ** 2) / (2 * V) + e * l * P,
        -((P - m - e * l * V) ** 2) / (2 * V) + e * l * m + e * e * l * l * V / 2,
    )
    print(
        "Both tilted packet norms, Fourier moments, chirp and inverse domain parameter passed"
    )


def area():
    w, v, d, a, b, z, k, h, mu = symbols("w v d a b z k h mu")
    equal(
        a * a / (2 * (1 - w)) + (a * a - b * b) / (2 * w) + b * b / (2 * (1 + w)),
        (a * a / (1 - w) - b * b / (1 + w)) / (2 * w),
    )

    def pressure(f):
        return cancel(
            (
                (f(1 - w + v) + f(1 - w - v)) / (1 - w)
                - (f(1 + w + v) + f(1 + w - v)) / (1 + w)
            )
            / (8 * pi * pi * w)
        )

    equal(
        pressure(lambda t: 2 * mu**3 / (3 * k * t)),
        2 * mu**3 / (3 * pi**2 * k * (1 - (w + v) ** 2) * (1 - (w - v) ** 2)),
    )
    equal(
        pressure(lambda t: 8 * mu**2 * z / 15),
        4 * mu**2 * z / (15 * pi**2 * (1 - w**2)),
    )
    # Generic Taylor coefficients around t=1, through cubic order.
    c0, c1, c2, c3 = symbols("c0 c1 c2 c3")

    def poly(t):
        return c0 + c1 * (t - 1) + c2 * (t - 1) ** 2 / 2 + c3 * (t - 1) ** 3 / 6

    J = pressure(poly)
    mean = {w: 0, v: 0}
    equal(J.subs(mean), (c0 - c1) / (2 * pi * pi))
    equal(diff(J, w, 2).subs(mean), -diff(poly(d) / d, d, 3).subs(d, 1) / (6 * pi * pi))
    equal(diff(J, v, 2).subs(mean), -(c3 - c2) / (2 * pi * pi))
    equal(diff(J, w, v).subs(mean))
    print(
        "Piecewise momentum areas, ABJM and massive endpoints, divided difference derivatives passed"
    )

    t, q = symbols("t q")
    M = mu - h * q * q / (4 * pi)
    U = integrate((M - k * t * q / 2) ** 2, (q, 0, z))
    V = integrate(M**2, (q, 0, z))
    W = k * t + h * z / pi
    branch = {mu: k * t * z / 2 + h * z * z / (4 * pi)}
    equal(diff(U, z).subs(branch))
    equal(diff(U, t, z).subs(branch))
    equal(diff(U, t, 2), k * k * z**3 / 6)
    equal(diff(U / t, t, 2), 2 * V / t**3)

    # Differentiate along the moving endpoint at fixed mu.
    def third(f):
        return (diff(f, t, 3) - k * z / W * diff(f, t, 2, z)).subs(branch).subs(t, 1)

    J0 = (V - k * k * z**3 / 12) / (2 * pi * pi)
    B = k * k * z**3 / (12 * pi * pi)
    u = k + h * z / pi
    vv = B * (1 + 3 * k / u)
    ww = 2 * J0 + B * (1 + k / u)
    end = {mu: k * z / 2 + h * z * z / (4 * pi)}
    equal(-third(U / t) / (6 * pi * pi), ww.subs(end))
    equal((diff(U, t, 2).subs(t, 1) - third(U)) / (2 * pi * pi), vv)
    equal(diff(J0, z).subs(end))
    N = diff(J0, mu)
    equal(N, mu * z / (pi * pi) - h * z**3 / (12 * pi**3))
    equal((diff(N, mu) + 2 * diff(N, z) / u).subs(end), z / pi**2 + k * z / (pi**2 * u))
    equal((3 * ww - vv - 4 * (mu * N - J0)).subs(end))
    print("Moving endpoint, Legendre curvature and complex Hessian identity passed")


def branch():
    Y, k, m, x = symbols("Y k m x", positive=True)

    def reduce_radical(f):
        n, d = cancel(f).as_numer_denom()
        divisor = x * x - 3 * (Y * Y - k * k)
        assert rem(d, divisor, x) != 0
        return factor(rem(n, divisor, x) / rem(d, divisor, x))

    z = pi * (x + I * (Y - k)) / m
    u = Y - I * x
    mu = pi * (x * Y / 2 - I * x**2 / 6) / m
    N = (4 * Y**3 - 3 * k * k * Y - k**3) / (3 * m * m)
    F0 = pi * x**3 * (4 * Y**2 + k**2) / (30 * m**3)
    Fp = -pi * (12 * Y**5 - 25 * k * k * Y**3 + 15 * k**4 * Y - 2 * k**5) / (30 * m**3)
    J = mu * N - F0 - I * Fp
    B = k * k * z**3 / (12 * pi * pi)
    equal(reduce_radical(mu + I * m * z**2 / (4 * pi) - k * z / 2))
    equal(reduce_radical(6 * N - 3 * k * (z / pi) ** 2 + I * m * (z / pi) ** 3))
    equal(
        reduce_radical(
            J
            - (
                mu**2 * z
                + I * mu * m * z**3 / (6 * pi)
                - m**2 * z**5 / (80 * pi * pi)
                - k * k * z**3 / 12
            )
            / (2 * pi * pi)
        )
    )
    s = 1 - k * k / (Y * Y)
    den = (1 + 3 * s) * (5 - s)
    for f, value in [
        (B * (1 + 3 * k / u), 10 * (1 - s) ** 2 / den),
        (2 * J + B * (1 + k / u), 2 * (15 + 18 * s - s * s) / (3 * den)),
    ]:
        real = reduce_radical(re(expand_complex(f)))
        equal(reduce_radical(real / F0), value)
        assert reduce_radical(im(expand_complex(f))) != 0
    print(
        "Real levels: scaled complex saddle and both real parts on the continued branch passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    cauchy()
    packets()
    area()
    branch()
