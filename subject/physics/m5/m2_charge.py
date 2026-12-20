"""Exact verification of two M2 line charges. Python 3 and SymPy, assertions enabled.

Independent AI calculation by Codex tensor-transfer reviewer, 2026-12-20.
"""

from itertools import combinations

from sympy import I, Matrix, cancel, diff, expand, integrate, oo, pi, symbols


def equal(a, b):
    err = cancel(a - b)
    assert err == 0, err


def add(*terms):
    out = {}
    for term in terms:
        for word, coeff in term.items():
            out[word] = out.get(word, 0) + coeff
    return {k: expand(v) for k, v in out.items() if expand(v) != 0}


def scale(s, p):
    return add({k: s * v for k, v in p.items()})


def sign(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


def wedge(*forms):
    out = {(): 1}
    for form in forms:
        terms = []
        for left, a in out.items():
            for right, b in form.items():
                if set(left).isdisjoint(right):
                    word = left + right
                    terms.append({tuple(sorted(word)): sign(word) * a * b})
        out = add(*terms)
    return out


def star(p, axes):
    result = {}
    for word, val in p.items():
        rest = tuple(i for i in axes if i not in word)
        result[rest] = val * sign(word + rest)
    return result


def radial():
    # s=r^2, eps is the squared smoothing length.
    s, eps, t = symbols("s eps t", positive=True)
    p = 1 / (4 * pi**2 * (s + eps))
    lap = 4 * s * diff(p, s, 2) + 8 * diff(p, s)
    equal(lap, -2 * eps / (pi**2 * (s + eps) ** 3))
    equal(integrate(pi**2 * s * lap, (s, 0, oo)), -1)
    equal(
        integrate(1 / (2 * pi * (s + t) ** 2), (t, 0, oo)) / (-2 * pi * I),
        I * p.subs(eps, 0),
    )
    # The line derivative of F restricts to a unit Cauchy residue in the limit.
    equal(integrate(eps / (s + eps) ** 2, (s, 0, oo)), 1)
    print(
        "four-dimensional magnetic flux -1; scalar completion +i*p; line residue PASS"
    )


def hodge():
    # Ordered orthonormal real axes on Sigma, C_w and C_z.
    a, b, c, d, e, f = [{(i,): 1} for i in range(6)]
    sigma, normal = wedge(a, b), add(wedge(c, d), wedge(e, f))
    dw, dz = add(c, scale(I, d)), add(e, scale(I, f))
    dwb, dzb = add(c, scale(-I, d)), add(e, scale(-I, f))
    w, wb, z, zb = symbols("w wb z zb")
    # The common denominator is 4*pi^2*r^4.
    hol = add(scale(-wb, dw), scale(-zb, dz))
    anti = add(scale(-w, dwb), scale(-z, dzb))
    dp = add(hol, anti)
    magnetic = star(dp, range(2, 6))
    H = add(magnetic, scale(I, wedge(sigma, dp)))
    assert star(H, range(6)) == scale(I, H)
    B = add(H, scale(-I, wedge(add(sigma, normal), dp)))
    assert B == scale(-2 * I, wedge(normal, hol))
    assert B == wedge(dw, dz, add(scale(zb, dwb), scale(-wb, dzb)))
    assert wedge(sigma, wedge(c, d, e, f)) == {tuple(range(6)): 1}
    print(
        "star6 H=iH; scalar subtraction leaves pure (2,1) kernel; primitive obstruction PASS"
    )


def pole():
    x, y, z1, z2, z, zb, wb = symbols("x y z1 z2 z zb wb")
    omega = Matrix.eye(3)
    ell = -y * z2 * omega[:, 0] + x * z1 * omega[:, 1]
    for j, (w, weight) in enumerate(((z2, y), (z1, x))):
        # j labels the tangent boundary plane. Plane 1-j has coordinate w.
        det = Matrix.hstack(ell, omega[:, 1 - j], omega[:, 2]).det()
        equal(det, -weight * w)
        equal(det.subs(w, 0), 0)
        s = w * wb + z * zb
        # Suppress b*alpha/(4*pi^2). B=dw dz (zb dwb - wb dzb)/s^2.
        F = -weight * zb / s
        equal(diff(F, wb) + det * zb / s**2, 0)
        equal(diff(F, zb) - det * wb / s**2, 0)
        equal((z * F / (4 * pi**2)).subs(w, 0), weight / (2 * pi * I) ** 2)
        equal(diff(-wb / s**2, wb) - diff(zb / s**2, zb), 0)
    print("both line Ward equations and closed source PASS; z1 gives y, z2 gives x")


def lift():
    x, y, z1, z2, c, d = symbols("x y z1 z2 chi1 chi2")
    # Rows are dz1,dz2. Columns are the independent coefficient forms dbar chi1,dbar chi2.
    ell = Matrix([-y * z2, x * z1])
    eta = Matrix.diag(d / (x * z1), c / (y * z2))
    g = 1 / (x * y * z1 * z2)
    for i in range(2):
        equal(diff(eta[i, 1], c) - diff(eta[i, 0], d), ell[i] * g)
        equal(Matrix.hstack(ell, eta[:, i]).det(), -diff(c * d, (c, d)[i]))
        # The compact Ward identity at fixed coefficient of each transverse one-form.
        D = Matrix(symbols("D1 D2"))
        S = Matrix(symbols("S1 S2"))
        Gp = symbols("Gprime")
        det = lambda a, b: Matrix.hstack(a, b).det()
        ward = (
            -g * det(ell, D)
            + diff(c * d, (c, d)[i]) * Gp
            + det(eta[:, 1].diff(c) - eta[:, 0].diff(d), D)
            - det(eta[:, i], ell * Gp + S)
        )
        equal(ward, -det(eta[:, i], S))
    # Test h against the field lift. After z integration by parts the spin
    # term is 2*chi*g; the form term is twice the determinant of eta.
    equal(2 * c * d * g + 2 * eta.det(), 4 * c * d * g)
    K = 2 * pi * I
    for m, nu in [(x, y), (y, x)]:
        # The Coulomb solution and the exponential use different independent inputs.
        b, hbar = symbols("b hbar")
        level = hbar * x * y / K**3
        charge = b * nu / K**2
        exponent = K / b * (-K / m)
        equal((level * exponent - charge).subs(hbar, -(b**2) / K), 0)
        equal((level * (K**2 / (b * x * y)) ** 2).subs(hbar, -(b**2) / K), -1 / (x * y))
        equal(exponent, -nu * K**2 / (b * x * y))
        # Cauchy and compact-test signs.
        equal((-K) * charge, -b * (x * y / K**2) * (K / m))
    print("compact potential lift and dual pairing PASS; both exponential charges PASS")
    print("Gaiotto-Rapcak derivative level -1/(xy); no primarity input")


if __name__ == "__main__":
    radial()
    hodge()
    pole()
    lift()
