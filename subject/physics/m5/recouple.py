"""Two-sheet four-point screening contours, null equations and braid checks."""

from itertools import combinations_with_replacement

from sympy import Matrix, Rational, cancel, diag, diff, eye, factor, sqrt, symbols


def zero(value):
    assert cancel(value) == 0, factor(value)


def zero_matrix(value):
    for entry in value:
        zero(entry)


def contour():
    Q = symbols("Q")
    C = Q + Q**-1
    D = C + 1
    E = C * D - 1
    basis = [(2, 2), (0, 2), (0, 0)]
    pairs = [p for p in combinations_with_replacement(range(4), 2) if p not in basis]
    pairs += basis
    # Fix the point in interval j and close the other above, then below.
    rows = []
    for r in (Q, 1 / Q):
        for j in range(4):
            rows.append(
                [
                    (r**u if v == j else 0) + (r ** (v - 1) if u == j else 0)
                    for u, v in pairs
                ]
            )
    M = Matrix(rows)
    det = M[:7, :7].det(method="domain-ge")
    zero(det - (Q - 1) ** 3 * (Q + 1) ** 4 * (Q**2 + 1) * (Q**2 + Q + 1) / Q**3)
    print("seven-row minor", factor(det))
    F = Matrix(
        [
            [1 / D, 1, E / D],
            [1 / D, (C - 1) / C, -E / (C * D)],
            [1 / D, -1 / C, 1 / (C * D)],
        ]
    )
    solution = {
        (0, 1): [0, -1 / C, -E / C],
        (0, 3): [0, -1 / C, 1 / C],
        (1, 2): [-1, -C, 0],
        (2, 3): [-1, 1, 0],
    }
    for channel, row in zip([(1, 1), (1, 3), (3, 3)], F.tolist(), strict=True):
        solution[channel] = row
    transfer = Matrix([solution[p] for p in pairs[:7]]).col_join(eye(3))
    zero_matrix(M * transfer)
    R = diag(Q**-2, -1 / Q, Q)
    zero_matrix(F * F - eye(3))
    zero_matrix((R * F) ** 3 - Q**-2 * eye(3))
    print("all eight contour identities, F^2 = I, (R F)^3 = Q^(-2) I")
    return F, Q


def nulls():
    p, d = symbols("p d")
    kappa = p * (p + d)
    h = 2 * p**2 / kappa - 1
    # Write A[-i] as x_i. Apply exact commuting rules on the first three levels.
    x, y, w = symbols("x y w")

    def l1(poly):
        return p * x * poly / kappa + y * diff(poly, x) + 2 * w * diff(poly, y)

    def l2(poly):
        return ((2 * p + d) * y / (2 * kappa) + x**2 / (4 * kappa)) * poly + w * diff(
            poly, x
        )

    l3 = (p + d) * w / kappa + x * y / (2 * kappa)
    zero(l1(l1(l1(1))) - 2 * (h + 1) * l2(l1(1)) + h * (h + 1) * l3)
    t, r = symbols("t r")
    h = 2 * t - 1
    indicial = (
        r * (r - 1) * (r - 2)
        - 2 * (h + 1) * r * (h + 1 - r)
        + h * (h + 1) * (r - 2 * h)
    )
    zero(indicial - (r - 2 + 4 * t) * (r - 1 + 2 * t) * (r - 2 * t))
    print("Fock level three, indicial polynomial", factor(indicial))


def yang_lee(F, Q):
    h = -Rational(1, 5)
    c = -Rational(22, 5)
    alpha = Rational(2, 5)
    zero(2 * (2 * h + 1) - 3 * alpha)
    zero(6 * h - (4 * h + c / 2) * alpha)
    z = symbols("z")
    # Ward image of L[-2] is u d/dz + v. Remove [z(1-z)]^(2/5).
    u = (z - 1) / z + z / (1 - z)
    v = h * (z**-2 + (1 - z) ** -2 + 2 / z + 2 / (1 - z))
    g = alpha * (1 / z - 1 / (1 - z))
    a, b, c = (Rational(k, 5) for k in (3, 4, 6))
    zero(z * (1 - z) * (2 * g - alpha * u) - c + (1 + a + b) * z)
    zero(z * (1 - z) * (diff(g, z) + g**2 - alpha * (u * g + v)) + a * b)
    phi = (1 + sqrt(5)) / 2
    # Work in the Laurent generator C=Q+1/Q before setting C=-phi.
    C = symbols("C")
    F5 = F.subs(Q + 1 / Q, C).subs(C, -phi)
    zero_matrix(F5[:2, 2:])
    zero_matrix(F5[:2, :2] - Matrix([[-phi, 1], [-phi, phi]]))
    # Formal Gamma(k/5), k=1..4, reduced by the Gamma shift relation.
    g1, g2, g3, g4 = symbols("g1:5")
    gamma = {
        -1: -5 * g4,
        1: g1,
        2: g2,
        3: g3,
        4: g4,
        6: g1 / 5,
        7: 2 * g2 / 5,
        9: 4 * g4 / 5,
    }
    A0 = g1**2 * g3**2 * gamma[9] / (2 * g4 * gamma[6] * gamma[7])
    A1 = g1**2 / g2 * g3 * g1 / g4
    gauss = Matrix(
        [
            [gamma[6] * gamma[-1] / (g3 * g2), gamma[6] * g1 / (g3 * g4)],
            [g4 * gamma[-1] / (g2 * g1), g4 * g1 / (g2 * g3)],
        ]
    )
    # Euler reflection gives g1*g4/(g2*g3)=sin(2 pi/5)/sin(pi/5).
    normalized = diag(A0, A1).inv() * F5[:2, :2] * diag(A0, A1)
    zero_matrix((normalized - gauss).subs(g1, phi * g2 * g3 / g4))
    print("Yang-Lee level two, Gauss (3/5,4/5;6/5), all four normalized entries")


if __name__ == "__main__":
    nulls()
    yang_lee(*contour())
