"""Exact SU(2) flavour vector and current norm on the massive CP3 solution."""

from vector import background


def mode():
    F, y, z, bar, _, _, s, R, q, _, C, b2, P, w1, w2, V, a, b, d, G, H, J, K = (
        background()
    )
    mu = (1 - y**2) * R
    W = 1 + s * (y + y**2 + y**3)
    gx = -b2 * C / 4  # b g_{xi xi}
    gy = 3 * b2 * R / ((1 - y**2) * q)  # b g_{yy}
    assert gy * gx == b2 / 4
    # F^Page_4/i in J1 J2, J1 Z, J2 Z and F^Page_6 in J1 J2 Z.
    P12, P13, P23 = z * G + a * b / z, z * H + a * d / z, z * J + b * d / z
    T = K + a * J + b * H + d * G + 2 * a * b * d / z**2
    assert not P12.diff(y) + (P13 - P23) / 2

    # Rows are affine functions of ell and X. No truncation in z or y.
    ids = range(3)
    one, ell, X = [tuple(F(int(i == j)) for j in ids) for i in ids]
    zero = (F(0),) * 3

    def lin(*terms):
        return tuple(sum(c * row[i] for c, row in terms) for i in ids)

    def dy(row):
        return lin((1, tuple(v.diff(y) for v in row)), (row[1], dell), (row[2], dx))

    h = (a.diff(y) - d / 2) / z
    dx = lin((1, ell), (-h, one))
    u = lin((a / z, one), (1, X))
    r0 = lin((z, u))
    D = y * (z + 1 / b2) / 2
    B = w1 * (1 + y * y * z) / 8
    c = lin((B, one), (-D, X))
    j = lin((D * w1 / (2 * C), one), (-(1 + y * y * z) / (C * b2), X))
    r2 = lin((1, c), (-z * G, one), (b, X))
    r3 = lin((1, r0), (D, one), (2 * D, ell))
    r1 = lin((w1 / w2, r2), (B, one), (2 * B, ell))
    # The NS equation determines ell'. The two RR Bianchi identities
    # below must hold independently for arbitrary local initial data.
    flux = P / (4 * b2)
    rhs = lin(
        (2 * mu / (b2 * w1), X),
        (K - z * V, r0),
        (z * J + w2 / w1 * a, r1),
        (z * H + w1 / w2 * b, r2),
        (z * G + V * d, r3),
    )
    dell = lin((1 / flux, rhs), (-flux.diff(y) / flux, ell))
    assert dy(lin((flux, ell))) == rhs

    x1 = lin((1, r1), (-a, u))
    x2 = lin((1, r2), (-b, u))
    x3 = lin((1, r3), (-d, u))
    assert lin((1, x2), (-1, c), (P12, one)) == zero
    assert lin((1, x3), (2, dy(c)), (P13, one)) == zero
    assert lin((2, dy(x1)), (-1, x3), (-4, j), (P13, one)) == zero
    assert lin((2, dy(x2)), (1, x3), (P23, one)) == zero

    M12 = lin((V, r3), (-a / z, x2), (-b / z, x1), (z * G, u))
    M13 = lin((w1 / w2, r2), (-a / z, x3), (-d / z, x1), (z * H, u))
    M23 = lin((w2 / w1, r1), (-b / z, x3), (-d / z, x2), (z * J, u))
    N = lin((-gx * w2 / 2, j), (-b / z, c))
    Q = lin((-gy * w2 / 2, c), (-b / z, j))
    assert lin((1, M23), (2, dy(N)), (-T, one)) == zero
    assert lin((2, dy(M12)), (1, M13), (-1, M23), (-4, Q), (-T, one)) == zero
    assert T and P12 and P13 and P23
    print("NS scalar equation implies all six sourced Page equations")

    north = (1 - s) / (1 + 3 * s)
    # X = X_pole + O(y-pole). With this shift the inhomogeneous term
    # in the second-order ODE is analytic, even at the resonant order.
    for pole, value, residue in [(-1, F(0), 2), (1, north, 1)]:
        t = y - pole
        assert (t * dell[1]).subs(y, pole) == -residue
        assert (t * t * dell[2]).subs(y, pole) == residue
        constant = dell[0] + dell[2] * value + dell[1] * h - h.diff(y)
        assert (t * constant).subs(y, pole) == 0
        constant.subs(y, pole)
        # Insert arbitrary X = value + t * free and arbitrary ell into
        # the polar components. All coefficients must remain bounded.
        for row, den in [(c, t), (j, F(1)), (r0, F(1)), (r1, w1), (r2, w2), (r3, F(1))]:
            for expr in (
                (row[0] + row[2] * value) / den,
                row[1] / den,
                t * row[2] / den,
            ):
                expr.subs(y, pole)
        if pole == -1:
            assert not r0[0].subs(y, pole)
        print(
            "Pole",
            pole,
            "indicial roots",
            -residue,
            1,
            "no resonant source, bounded fluxes",
        )

    # Regular gauge-invariant data when the mass tends to zero. The
    # Page-gauge potential itself need not have a finite limit.
    def massless(row):
        return (row[0] + row[1] / 2 + row[2] * (1 + y) / 2).subs(z, 0)

    assert not massless(dell)
    assert massless(dx) == F(1) / 2
    assert massless(c) == (1 - y * y) / 4 and massless(j) == F(1) / 2
    assert [massless(t) for t in (r0, r1, r2, r3)] == [
        -(1 + y) / 2,
        (1 + y) / 2,
        F(0),
        (y - 1) / 2,
    ]
    print("ABJM limiting mode solves the scalar equation with both boundary conditions")

    # Three times the averaged density, including the Einstein term.
    terms = [
        (V, r0),
        (w2 / w1, r1),
        (w1 / w2, r2),
        (V, r3),
        (2 * gy * w2, c),
        (2 * gx * w2, j),
        (flux, ell),
        (2 * mu / (b2 * w1), X),
        (mu * (2 * w1 - C) / 16, one),
    ]
    density = [
        [sum(weight * v[i] * bar(v[k]) for weight, v in terms) for k in ids]
        for i in ids
    ]
    assert density[1][1] == mu / 2
    # Primitive in the basis (1,ell,X), with the second factor conjugated.
    p0 = 15 * (4 - y * y)
    p1 = -(10 * y**5 - 10 * y**4 - 104 * y**3 - 67 * y**2 - 122 * y - 4)
    p2 = -y * (5 * y**6 - 3 * y**5 + 43 * y**4 - 66 * y**3 - 61 * y * y - 82 * y - 3)
    p3 = y * y * (y * y + y + 1) * (9 * y**5 - 9 * y**4 + 13 * y**3 - 7 * y * y + y - 6)
    primitive = (1 + y) ** 2 * (p0 + s * p1 + s**2 * p2 + s**3 * p3) / (120 * W**2)
    f = -y * mu * w1 / 16
    g = w1 * (3 - (1 - s) * y - 3 * s * y**4) / 16
    m = [
        [primitive, f, g],
        [f, F(0), mu / 4],
        [g, mu / 4, -y * (1 + s - 2 * s * y * y) / 2],
    ]
    flow = [zero, dell, dx]

    def check_derivative(coefficients, result):
        for i in ids:
            for k in ids:
                change = sum(
                    flow[n][i] * coefficients[n][k]
                    + coefficients[i][n] * bar(flow[n][k])
                    for n in ids
                )
                assert coefficients[i][k].diff(y) + change == result[i][k]

    check_derivative(m, density)
    print(
        "Full Einstein, NS and RR stress is an on-shell derivative, all nine coefficients"
    )

    def boundary(pole, val):
        assert not f.subs(y, pole) and not mu.subs(y, pole)
        return (primitive + 2 * g * val + m[2][2] * val**2).subs(y, pole)

    assert primitive.subs(y, 1) == (5 + 3 * s) * (s * s + 54 * s + 9) / (
        30 * (1 + 3 * s) ** 2
    )
    assert not boundary(-1, 0)
    norm = boundary(1, north) / 3
    assert norm == 2 * (15 + 18 * s - s * s) / (45 * (1 + 3 * s))
    single = 15 * norm / (2 * (5 - s))
    relative = 10 * (1 - s) ** 2 / ((5 - s) * (1 + 3 * s))
    assert 2 * single == 2 * (15 + 18 * s - s * s) / (3 * (1 + 3 * s) * (5 - s))
    assert 6 * single - relative == 4
    assert single.subs(z, 0) == 1
    print("Cartan norm / (32 pi^3) =", norm)
    print("Paired w susceptibility agrees with the continued gas and 3 Jww - Jvv = 4 F")

    # Second primitive. Its two boundary values and the first primitive
    # determine the projection onto the neutral spin-two mode y.
    p0 = 15 * (4 + y - y * y)
    p1 = -(10 * y**5 - 15 * y**4 - 93 * y**3 - 86 * y**2 - 88 * y + 20)
    p2 = -y * (5 * y**6 - 11 * y**5 - 28 * y**4 - 104 * y**3 - 53 * y * y - 36 * y + 15)
    p3 = y**3 * (y * y + y + 1) * (3 * y**4 - 6 * y**3 + 7 * y * y - 11 * y + 3)
    second = (1 + y) ** 3 * (p0 + s * p1 + s**2 * p2 + s**3 * p3) / (240 * W**2)
    f2 = P * w1 / 32
    g2 = -y * s * (1 - y * y) ** 2 * w1 * (2 - s * (1 + y * y)) / (48 * R)
    m2 = [[second, f2, g2], [f2, F(0), F(0)], [g2, F(0), mu / 4]]
    check_derivative(m2, m)
    for pole in (-1, 1):
        assert not f2.subs(y, pole) and not g2.subs(y, pole)
    assert not second.subs(y, -1)
    assert second.subs(y, 1) == boundary(1, north)
    # At the north pole on Y=0 the angular RR terms vanish. Compare
    # with the projection of the full density onto constant functions.
    equator = north**2 / w1.subs(y, 1) + w1.subs(y, 1) / 16
    mean = norm * 15 / (4 * (5 - s))
    assert equator - mean == -2 * s * (9 - s) / (3 * (1 + 3 * s) * (5 - s))
    print("Flavour projection onto y vanishes, angular profile differs from the mean")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    mode()
