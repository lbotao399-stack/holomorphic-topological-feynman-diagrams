"""The wall wheel with a localized instanton, the normal bundle and the tensor branch."""

from sympy import Rational as F
from sympy import expand, factor, simplify, summation, symbols


def equal(*values):
    for v in values[1:]:
        assert simplify(v - values[0]) == 0


def check():
    p, z, x, u, v, y, l, r = symbols("p z x u v y l r")
    q, m, j = symbols("Q m j", integer=True, positive=True)
    # p, z are tangent, l and r are c2(L), c2(R) on the normal bundle.
    chi = l - r
    pn = -2 * (l + r)
    pt = p + pn
    zt = z + pn * p + chi**2
    X = (pt**2 - 4 * zt) / 192
    I = x + pt / 4
    equal(X, -(chi**2 + z - (pn - p) ** 2 / 4) / 48)

    def diagonal(field):
        # Open supertrace plus half the closed supertrace, with all terms
        # retained prior to Thom reduction. v is the sixth tangent trace.
        a, t, u = 2 * field, -pt, pt**2 - 2 * zt
        gauge = (
            15 * a**3
            - F(45, 2) * a**2 * t
            + 60 * a * (u / 16 + 5 * t**2 / 32)
            - 248 * (v / 504 + t * u / 192 + 5 * t**3 / 1152)
        )
        half = (62 * v / 63 - 7 * t * u / 6 + 5 * t**3 / 18) / 2
        return expand((gauge + half) / 720)

    def thom(value, euler):
        # Push forward T^k = T e^(k-1), k>=1, discarding the background.
        assert value.subs(y, 0) == 0
        return expand(sum(value.coeff(y, k) * euler ** (k - 1) for k in range(1, 4)))

    equal(diagonal(x), I**3 / 6 + I * X)
    delta = expand(diagonal(x + q * y) - diagonal(x))
    assert delta.as_poly(y).degree() == 3
    anomaly = thom(delta, chi)
    equal(anomaly, q**3 * chi**2 / 6 + q**2 * chi * I / 2 + q * (I**2 / 2 + X))
    print(
        "Thom powers 1,2,3 in cubic flux",
        *[delta.coeff(y, d).coeff(x, 3 - d) for d in (1, 2, 3)],
    )
    independent = anomaly.subs({l: 0, r: 0})
    equal(independent, q * ((p**2 - 4 * z) / 192 + (x + p / 4) ** 2 / 2))
    print(
        "coefficients of normal c2(L)^2, x c2(L), x c2(R)",
        *[
            factor(anomaly.coeff(l, 2)),
            factor(anomaly.coeff(l, 1).coeff(x, 1)),
            factor(anomaly.coeff(r, 1).coeff(x, 1)),
        ],
    )

    hyper = (7 * p**2 - 4 * z) / 5760 + p * l / 48 + l**2 / 24
    single = X + chi**2 / 24
    tensor = (23 * p**2 - 116 * z) / 5760 + p * r / 48 + r**2 / 24
    equal(single, tensor + hyper)
    source = I + (j - F(1, 2)) * chi
    equal(anomaly, q * single + summation(source**2 / 2, (j, 1, q)))
    interacting = expand(anomaly - hyper)
    equal(interacting.subs(q, 1), tensor + (x + p / 4 - r) ** 2 / 2)
    assert not expand(interacting.subs(q, 1)).has(l)
    print("one E-string, free hyper subtracted: independent of L")
    rank = q - m
    moved = rank * X + rank**3 * chi**2 / 24
    split = anomaly - anomaly.subs(q, m) - moved
    equal(split, rank * (I + (q + m) * chi / 2) ** 2 / 2)
    equal(anomaly, anomaly.subs(q, m) + anomaly.subs({q: rank, x: x + m * chi}))
    print("all ranks: separated tensors, partial stack and shifted composition pass")

    s, c2, c3, n = symbols("s c2 c3 n")
    test = {p: s**2 - 2 * c2, z: c2**2 - 2 * s * c3, l: -(u**2), r: -(s**2) / 4}
    normal = s**2 / 4 - u**2
    equal(chi.subs(test), normal)
    equal(X.subs(test), (s * c3 - c2 * normal) / 24)
    equal(source.subs(test), x + (s**2 - c2) / 2 + (j - 1) * normal)
    twisted = q * (n**2 + s * c3 - c2 * n) / 24 + summation(
        (x + (s**2 - c2) / 2 + (j - 1) * n) ** 2 / 2, (j, 1, q)
    )
    equal(anomaly.subs(test), twisted.subs(n, normal))
    cy = expand(interacting.subs(test).subs(s, 0))
    equal(cy.subs(q, 1), x**2 / 2 - x * c2 / 2 + 29 * c2**2 / 240)
    print("Calabi-Yau threefold, interacting rank one", cy.subs(q, 1).expand())
    print("Calabi-Yau threefold, interacting residual u^4", factor(cy.coeff(u, 4)))
    equal(cy.coeff(u, 4), (q - 1) * (4 * q**2 - 2 * q + 1) / 24)

    # Controls: neither replacing the half by a full closed loop nor
    # ignoring Thom self-intersection meets all the stated equations.
    assert expand(diagonal(x)).coeff(v) == 0
    assert F(62, 63) / 2 - F(248, 504) == 0 and F(62, 63) - F(248, 504) != 0
    assert simplify(thom(delta, 0) - anomaly) != 0
    print("full closed loop and zero self-intersection controls fail as required")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
