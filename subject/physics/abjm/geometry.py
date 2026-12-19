"""Massive CP^3. Symbolic identities in the original AJTZ and PPT systems.

AJTZ (5.4)-(5.27), (5.41)-(5.43), (A.12), arXiv:1007.2451v2.
PPT (4.52), (4.60), arXiv:1805.03661v2.
All checks are rational identities or square-root identities on the stated branch.
"""

from sympy import Rational as Q, diff, factor, limit, pi, sqrt, symbols, integrate


def equal(a, b=0):
    assert factor(a - b) == 0, factor(a - b)


def flow(x, y, u, v):
    # Independent variables x=cos(2t), y=sin(2psi), u=w1, v=w2.
    X, Z = 1 - x**2, 1 - y**2
    C = x**2 * Z - 1
    D = C * (u + v) * Z + 2 * u * v
    dy = -y * Z * (C * (u + v) + 2 * x**2 * u * v) / (x * X * D)
    du = -u * C * (u * v - 2 * v - 2 * y**2 * u) / (x * X * D)
    dv = -v * C * (u * v - 2 * u - 2 * y**2 * v) / (x * X * D)
    return dy, du, dv


def first_integral():
    x, y, u, v = symbols("x y u v")
    X, Z = 1 - x**2, 1 - y**2
    C = x**2 * Z - 1
    dy, du, dv = flow(x, y, u, v)
    q = 1 + x * X * dy / y
    equal(q, -2 * C * u * v / (C * (u + v) * Z + 2 * u * v))
    # Diagonal S^2, pullback of J1 and J2 equal. Coefficients from A.12.
    # Strip c exp(-4A) from the flux coefficients, and exp(2A) from each
    # pair of form directions. Retain the actual F_0 via T.
    T = -sqrt(X) * x * Z / (2 * y)
    k2 = (2 * C + u) / (2 * u * sqrt(Z) * x)
    g2 = -(2 * C + v) / (2 * v * sqrt(Z) * x)
    tk2 = 2 * (2 * C * (u + v) + 3 * u * v) / (u * v)
    tk4 = y * (2 * C + 3 * v) / (2 * v * sqrt(X) * sqrt(Z))
    tg4 = -y * (2 * C + 3 * u) / (2 * u * sqrt(X) * sqrt(Z))
    # Density divided by c in dx wedge da wedge J.
    qx = -sqrt(Z) * q / (16 * X)
    diagonal = qx * (u * tk4 + v * tg4 - T * tk2 * (u * k2 + v * g2)) / 4
    potential = x * C * (u - v) / (64 * y * sqrt(X))
    derivative = (
        diff(potential, x)
        + diff(potential, y) * dy
        + diff(potential, u) * du
        + diff(potential, v) * dv
    )
    equal(derivative, diagonal)
    assert factor(derivative - qx * (u * tk4 + v * tg4) / 4) != 0
    # Endpoints x = +/-1. Use a signed slope p>0 in this check.
    p, w0, s, L, gs = symbols("p w_0 s L g_s", positive=True)
    end = potential.subs({x: sqrt(1 - s**2), y: p * s, u: w0, v: 0})
    north = limit(end, s, 0, dir="+")
    equal(north, -w0 * (1 + p**2) / (64 * p))
    south = -north
    c = 8 * L**3 / (gs * sqrt(1 + p**2))
    f4 = factor(c * (south - north) * (4 * pi) ** 2 / 2 * gs / L**3)
    equal(f4, 2 * pi**2 * w0 * sqrt(1 + p**2) / p)
    equal(2 * pi**2 * w0 * sqrt(1 + p**2) / (p * f4), 1)
    print("AJTZ diagonal Page density = derivative. Omitting F2^2 fails.")
    print("f4 =", f4, "mass prefactor = 1")


def profile(z, h):
    # z=x_PPT/x_+, h=x_+^4. These are local Python variables.
    W = 3 - h * (1 + z**2 + z**4)
    C = -(1 - z**2) * (3 - h - 2 * h * z**2) / W
    u = 2 * (1 + z) * (1 - h * z**2) / (1 + h * (z + z**2 + z**3))
    v = u.subs(z, -z)
    x2 = factor(1 + C / (1 + 3 * h * z**4))
    y2 = factor(1 - (1 + C) / x2)
    return W, C, u, v, x2, y2


def ppt():
    r, z = symbols("r z", positive=True)
    h = r**4
    g1 = -(1 - h) / (2 * r)
    g2 = -g1
    beta = r**2 * (3 - h) / 2
    x = r * z
    q = x**6 + 3 * (2 * g1 * g2 - beta) * x**4 + 4 * (g1 + g2) * x**3 + 3 * x**2 - beta
    dq = diff(q, z) / r
    u1 = 12 * (1 + 2 * g1 * x - x**4)
    u2 = 12 * (1 + 2 * g2 * x - x**4)
    W, C, u, v, _, _ = profile(z, h)
    equal(q, r**2 * (1 - z**2) ** 2 * (2 * h * z**2 + h - 3) / 2)
    equal(4 * dq / (x * u1), u)
    equal(4 * dq / (x * u2), v)
    equal(4 * q / (x * dq - 4 * q), C)
    warp = factor(x**2 - 4 * x * q / dq)
    equal(warp / r**2, W / (3 * (1 - h * z**2)))
    # Four times the angular sphere coefficients are w_i.
    # Product of the radial and fibre metric components after restoring
    # the warp and changing x to z, divided by its endpoint scale L^4.
    equal(warp / r**2 * (-dq * r**2 / (4 * x * q)) * (-q / (x * dq - 4 * q)), Q(1, 4))
    # Dilaton from PPT in units of its value at the smooth endpoint.
    dil = factor(dq / (x * u1 * u2))
    normalized = factor(dil / limit(dil, z, 1))
    _, _, _, _, x2, y2 = profile(z, h)
    equal(normalized, (1 + 3 * h) * (1 - y2) * (1 - x2) / (-C))
    print("PPT double zeros, sphere radii, warp, radial metric and dilaton passed")


def ajtz():
    z, h = symbols("z h", positive=True)
    W, C, u, v, x2, y2 = profile(z, h)
    X, Z = 1 - x2, 1 - y2
    equal(C, x2 * Z - 1)
    equal(x2 * y2, 3 * h * z**4 * X)
    # Cross-multiply the unsquared ODEs, then substitute squares. The sign
    # of sin(2psi) is fixed by the warp equation, not lost by squaring.
    x0, y0 = symbols("x0 y0")
    dy, du, dv = flow(x0, y0, u, v)

    def squares(expr):
        return expr.subs({x0**2: x2, y0**2: y2}, simultaneous=True)

    equal(diff(y2, z), diff(x2, z) * y2 / x2 * squares(dy * x0 / y0))
    equal(2 * x2 * diff(u, z), diff(x2, z) * squares(du * x0))
    equal(2 * x2 * diff(v, z), diff(x2, z) * squares(dv * x0))
    equal(u.subs(z, 1), 4 * (1 - h) / (1 + 3 * h))
    equal(v.subs(z, 1), 0)
    equal(limit(y2 / X, z, 1), 3 * h)
    w0 = u.subs(z, 1)
    equal(
        4 * diff(u, z).subs(z, 1) / diff(X, z).subs(z, 1),
        4 + 12 * h - 2 * w0 + 6 * h * w0,
    )
    equal(4 * diff(v, z).subs(z, 1) / diff(X, z).subs(z, 1), 4 + 12 * h)
    # sin(2psi)*cos(2t)=psi_1*z^2*sin(2t)
    equal(z**2 / (1 + C), W / (3 * (1 - h * z**2)))
    q = 1 + x2 * X * diff(y2, z) / (y2 * diff(x2, z))
    equal(-z * q * diff(x2, z) / (8 * x2 * X), -Q(1, 2))
    print("AJTZ 3 ODEs, polar expansions, warp and fibre area passed")
    print("psi_1^2=3h, w_0=", factor(w0))


def six_potential(z, h, W):
    # Odd rational primitive in the coordinate z, including the pole sign.
    return (
        z
        / 4
        * (
            -1
            - (2 * h * (1 + h) * z**2 - 11 * h - 2) / (h * W)
            - 3 * ((h**2 - 4 * h - 4) * z**2 - 4 * h + 5) / W**2
            - 3
            * ((h**3 - 6 * h**2 - 12 * h - 1) * z**2 - 6 * h**2 + 15 * h + 9)
            / (h * W**3)
        )
    )


def periods():
    z, h = symbols("z h", positive=True)
    W, C, u, v, x2, y2 = profile(z, h)
    p = sqrt(3 * h)
    # p B0/L^2 and F4/(F0 L^4) from AJTZ (5.12), (A.12).
    a = factor(-(2 * C + u) / (4 * z))
    b = factor((2 * C + v) / (4 * z))
    f = factor((1 + C) * (2 * C * (u + v) + 3 * u * v) / (2 * u * v * z**2))
    g1 = factor(z * u * (2 * C + 3 * v) / (8 * v))
    g2 = factor(-z * v * (2 * C + 3 * u) / (8 * u))
    g12 = factor(z**2 * (2 * C * (u + v) + u * v) / (16 * (1 + C)))
    # Closed Page four-form: d(da+A2-A1)=J2-J1.
    G12 = factor(g12 - a * b / (3 * h))
    G1 = factor(g1 - a * f / (3 * h))
    G2 = factor(g2 - b * f / (3 * h))
    equal(diff(G12, z), G1 - G2)
    assert factor(diff(g12, z) - g1 + g2) != 0
    four = z * (1 - h) * (1 - h * z**2) / (2 * h * W)
    equal(G1 + G2, diff(four, z))
    f0 = -p / sqrt(1 + 3 * h)
    f4 = factor((4 * pi) ** 2 / 2 * f0 * (four.subs(z, -1) - four.subs(z, 1)))
    equal(f4, 2 * pi**2 * u.subs(z, 1) * sqrt(1 + 3 * h) / p)
    print("Page Bianchi dF4=0. Using the untwisted flux fails.")
    # F6 - F2 F4/F0 + F2^3/(3 F0^2). Orientation from north to south.
    k6 = -3 * u * v / 32 + a * g2 + b * g1 + f * g12 - 2 * a * b * f / (3 * h)
    potential = six_potential(z, h, W)
    equal(diff(potential, z), k6)
    integral = factor(potential.subs(z, -1) - potential.subs(z, 1))
    equal(integral, (1 + 3 * h) / (9 * h))
    f6 = factor((4 * pi) ** 3 * integral / sqrt(1 + 3 * h))
    # AJTZ (5.26).
    rho = factor(-8 * f4**3 / (9 * f6**2 * f0))
    equal(rho, (1 - h) ** 3 / (1 + 3 * h) ** 2)
    equal(diff(rho, h), -3 * (1 - h) ** 2 * (h + 3) / (1 + 3 * h) ** 3)
    print("f4 =", f4, "f6 =", f6)
    print("rho =", rho, "derivative =", factor(diff(rho, h)))
    # Angular measure and dilaton for the Einstein term.
    weight = factor(-u * v * C / ((1 - x2) * (1 - y2)))
    equal(weight, 4 * (1 - z**2) * (1 - h * z**2))
    volume = factor((4 * pi) ** 3 * integrate(weight, (z, -1, 1)) / 2048)
    equal(volume, pi**3 * (5 - h) / 30)
    free = factor(pi / 2 / (8 * pi**6) * volume * 64 / (1 + 3 * h))
    equal(free, 2 * (5 - h) / (15 * pi**2 * (1 + 3 * h)))
    print("Einstein integral / (L^2 c^2) =", volume)
    print("F gs^2 (ls/L)^8 =", free)


def large_gauge():
    m, k, n4, n, b = symbols("n_0 n_2 n_4 n_6 b")
    q = k**2 - 2 * m * n4
    t = k**3 - 3 * m * k * n4 + 3 * m**2 * n
    shift = {
        k: k + b * m,
        n4: n4 + b * k + b**2 * m / 2,
        n: n + b * n4 + b**2 * k / 2 + b**3 * m / 6,
    }
    equal(q.xreplace(shift), q)
    equal(t.xreplace(shift), t)
    equal(shift[n4].subs(b, -k / m), -q / (2 * m))
    equal(shift[n].subs(b, -k / m), t / (3 * m**2))
    print("Both integer flux combinations invariant under the Page shift")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    first_integral()
    ppt()
    ajtz()
    periods()
    large_gauge()
