"""Local M5 source, line descent, Wick contractions. Python 3 and SymPy.

No external data access. Run with assertions enabled.
Codex tensor-transfer reviewer, independent AI calculation, 2026-12-20.
"""

from itertools import combinations

from sympy import I, Matrix, Symbol, cancel, diff, expand, factorial, pi, symbols


def equal(a, b):
    err = cancel(a - b)
    assert err == 0, err


def sign(ordered):
    return (-1) ** sum(a > b for a, b in combinations(ordered, 2))


def add(*forms):
    result = {}
    for form in forms:
        for key, value in form.items():
            result[key] = result.get(key, 0) + value
    return {k: expand(v) for k, v in result.items() if expand(v) != 0}


def scale(c, form):
    return add({k: c * v for k, v in form.items()})


def wedge(*forms, separate=False):
    """If separate, the first two axes are coefficient forms, not holomorphic slots."""
    result = {(): 1}
    for form in forms:
        nxt = {}
        for left, a in result.items():
            for right, b in form.items():
                if set(left).intersection(right):
                    continue
                word = left + right
                if separate:
                    s = sign([i for i in word if i < 2]) * sign(
                        [i for i in word if i >= 2]
                    )
                else:
                    s = sign(word)
                key = tuple(sorted(word))
                nxt[key] = nxt.get(key, 0) + a * b * s
        result = add(nxt)
    return result


def star(form, dimension):
    out = {}
    for key, value in form.items():
        comp = tuple(i for i in range(dimension) if i not in key)
        out[comp] = sign(key + comp) * value
    return out


def same_form(a, b):
    for key in set(a).union(b):
        equal(a.get(key, 0), b.get(key, 0))


def flux():
    n, G, rho, m, q = symbols("n G rho m Q")
    pole = lambda t: t * n / 2 + G + rho * n
    push = lambda d: cancel((pole(1) ** d - pole(-1) ** d) / n)
    equal(push(1), 1)
    equal(push(2) / 2, G + rho * n)
    equal(push(3) / 6, n**2 / 24 + (G + rho * n) ** 2 / 2)
    # An interval of brane multiplicity m, centred on the charge rho.
    equal(((rho + m / 2) ** 3 - (rho - m / 2) ** 3) / 3, m * rho**2 + m**3 / 12)
    # Adjacent unit intervals telescope from -Q/2 to Q/2.
    equal(((q / 2) ** 3 - (-q / 2) ** 3) / 3 - q / 12, (q**3 - q) / 12)
    print("tube: dH=G+rho*n; cubic push/6=n^2/24+(G+rho*n)^2/2; telescoping PASS")


def kinetic():
    dx, dy, du, dv, dr, ds = [{(i,): 1} for i in range(6)]
    area1, area2 = wedge(dx, dy), wedge(du, dv)
    alpha = add(area1, scale(-1, area2))
    dz, db = add(dr, scale(I, ds)), add(dr, scale(-I, ds))
    same_form(wedge(alpha, add(area1, area2)), {})
    same_form(star(alpha, 4), scale(-1, alpha))
    equal(wedge(alpha, alpha)[tuple(range(4))], -2)
    current, source = wedge(alpha, dz), wedge(alpha, db)
    same_form(star(current, 6), scale(I, current))
    same_form(star(source, 6), scale(-I, source))
    same_form(wedge(current, source), scale(-1, wedge(source, current)))
    equal(wedge(current, source)[tuple(range(6))], 4 * I)
    # A1, derivative of A2, B_0. Axes 0-2 are holomorphic, 3-5 antiholomorphic.
    slots = [{(i,): 1} for i in range(6)]
    term12 = wedge(*(slots[i] for i in (3, 0, 4, 1, 2, 5)))
    term21 = wedge(*(slots[i] for i in (4, 0, 3, 1, 2, 5)))
    equal(term12[tuple(range(6))], -1)
    equal(term21[tuple(range(6))], 1)
    # Witten's local unit-flux variation and the coupled chirality.
    a = pi / 2
    equal(I * pi / (2 * a), I)
    same_form(add(scale(I * pi, current), scale(-pi, star(current, 6))), {})
    same_form(
        add(scale(I * pi, source), scale(-pi, star(source, 6))),
        scale(2 * pi * I, source),
    )
    print(
        "primitive alpha^2=-2; star(current)=+i; star(source)=-i; cross=+2*pi*i*dBeta^C"
    )

    hbar, rho = symbols("hbar rho")
    K = 2 * pi * I
    # The coefficient of |df|^2 in integral units and in scalar U normalization.
    physical = -a * 2
    scalar = -wedge(dz, db)[(4, 5)] / 4
    twisted = -2 * scalar / (2 * hbar)
    b2 = cancel(physical / twisted)
    equal(b2, -hbar * K)
    # Independent two-point function. The inverse Laplacian is log |z|^2/(4*pi).
    physical_pole = 1 / (8 * pi * physical)
    twisted_pole = -hbar / (2 * K)
    equal(twisted_pole / physical_pole, b2)
    # Vertex coefficient for tr(A wedge dA) wedge B; checked in both directions.
    lam_over_b = -rho / (2 * K**2)
    equal(lam_over_b * b2 / hbar, rho / (2 * K))
    lam2 = cancel(lam_over_b**2 * b2)
    equal(lam2, -hbar * rho**2 / (4 * K**3))
    equal(-2 * K**3 * lam2 / hbar, rho**2 / 2)
    print("b^2=-hbar*(2*pi*i); lambda^2=-hbar*rho^2/(4*(2*pi*i)^3); tree=+rho^2/2")


def descent():
    # Coefficient forms 0,1 are dbar z1,dbar z2. Holomorphic axes 2,3,4.
    dc, dd, dz1, dz2, dz = [{(i,): 1} for i in range(5)]
    w = lambda *args: wedge(*args, separate=True)
    x, y, z1, z2 = symbols("x y z1 z2")
    c, d = symbols("chi1 chi2")
    f, fp, h, hp = symbols("f fp h hp")
    ell = add(scale(x * z1, dz2), scale(-y * z2, dz1))
    eta = add(scale(d / (x * z1), w(dc, dz1)), scale(c / (y * z2), w(dd, dz2)))
    g = scale(1 / (x * y * z1 * z2), w(dc, dd))
    vol = w(dz1, dz2, dz)

    def derive(form, changes):
        return add(
            *(
                w(axis, {key: diff(value, var) * factor})
                for var, axis, factor in changes
                for key, value in form.items()
            )
        )

    dbar = lambda form: derive(form, [(c, dc, 1), (d, dd, 1)])
    hol = lambda form: derive(
        form, [(z1, dz1, 1), (z2, dz2, 1), (f, dz, fp), (h, dz, hp)]
    )
    same_form(hol(ell), scale(x + y, w(dz1, dz2)))
    same_form(w(ell, hol(ell)), {})
    same_form(dbar(eta), w(g, ell))
    same_form(w(ell, eta), scale(-1, w(dbar({(): c * d}), dz1, dz2)))
    uf, vf, bf = {(): c * d * fp}, scale(f, g), scale(-f, eta)
    uh, vh, bh = {(): c * d * hp}, scale(h, g), scale(-h, eta)
    same_form(add(dbar(bf), w(vf, ell)), {})
    same_form(add(w(dbar(uf), vol), w(ell, hol(bf))), {})
    same_form(dbar(vf), {})
    print(
        "MC section ell; closed compact representatives; horizontal and transverse signs PASS"
    )

    spin = w(add(scale(-1, w(uf, vh)), w(vf, uh)), vol)
    tensor = scale(-1, w(bf, hol(bh)))
    density = w(g, vol)
    same_form(spin, scale(c * d * (f * hp - fp * h), density))
    same_form(tensor, scale(2 * c * d * f * hp, density))

    K = 2 * pi * I
    value = -(K**2) / (x * y)
    norm = 1 / value

    def integrated(form):
        # Collapse fh' and -f'h by integration by parts, use the two Stokes factors.
        key = tuple(range(5))
        expr = expand(cancel(form[key] / density[key]))
        coeff = expr.coeff(f * hp) - expr.coeff(fp * h)
        assert (
            expand(expr - expr.coeff(f * hp) * f * hp - expr.coeff(fp * h) * fp * h)
            == 0
        )
        return cancel(
            norm**2 * value * (coeff.coeff(c * d) / 4 + coeff.subs({c: 0, d: 0}))
        )

    equal(integrated(spin), norm / 2)
    equal(integrated(tensor), norm / 2)
    equal(integrated(add(spin, tensor)), norm)
    # A second delta representative pairs only with -chi f' h. Integration by parts flips it.
    delta_density = -norm * uf[()] * h
    delta_coeff = -expand(delta_density.subs({c: 1, d: 1})).coeff(fp * h)
    equal(integrated(add(spin, tensor)), delta_coeff)
    print("bracket doublet=tensor=-xy/(2*(2*pi*i)^2); normalized delta agrees")
    z, w0, hbar = symbols("z w hbar")
    pole = cancel(hbar * norm * (z - w0) ** 2 * diff(-1 / (K * (z - w0)), w0))
    equal(pole, hbar * x * y / K**3)
    # Invert the scalar kinetic operator at nonzero formal momentum, including e^S sign.
    p, pb = symbols("p pbar")
    inverse = 1 / (K**2 * p * pb / (x * y))
    equal(-hbar * p * inverse, hbar * norm / pb)

    # Odd source order alpha, beta, theta in c=alpha*(X+A)+beta*theta*O.
    assert sign((0, 1, 2)) == 1 and sign((1, 2, 0)) == 1
    eps = Matrix([[0, 1], [-1, 0]])
    u, v = Matrix([1, 0]), Matrix([0, 1])
    equal(((eps * u).T * eps.inv() * (eps * v))[0], -1)
    # [ell*u, -dz*v] gives the transverse rotation and the spin compensation.
    equal(-(u.T * eps * (-v))[0], 1)
    same_form(w(ell, dz), add(scale(x * z1, w(dz2, dz)), scale(-y * z2, w(dz1, dz))))
    spin_block = -(x + y) * (u * (-v).T * eps + (-v) * u.T * eps) / 2
    assert spin_block == -(x + y) * Matrix.diag(1, -1) / 2
    t = Symbol("t")
    spin_weight = spin_block[0, 0] + t / 2
    equal((x + y + t) ** 2 / 4 - spin_weight**2, (x + y) * t)
    fpp = Symbol("fpp")
    xo = w(scale(fpp, dz), hol(ell))
    ao = w(scale(2 * (fpp / 2), dz), hol(ell))
    same_form(xo, ao)
    same_form(add(xo, ao), scale(2 * (x + y) * fpp, vol))
    print("level=+hbar*xy/(2*pi*i)^3; XO=AO=(x+y)*f''; field shift positive")


def wick():
    # Wick expand the poles after Taylor expansion at w; j[k] is the k-th derivative at w.
    s, lev, lam, x, y, hbar, rho = symbols("s kappa lambda x y hbar rho")
    j = symbols("j0:4")
    jz = sum(j[i] * s**i / factorial(i) for i in range(len(j)))
    improve = -2 * (x + y) * lam / lev
    pair = lev / s**2
    TJ = 2 * jz * pair / (2 * lev) + improve * diff(pair, s)
    TT = (2 * pair**2 + 4 * pair * jz * j[0]) / (2 * lev) ** 2
    TT += improve / lev * (j[0] - jz) * diff(pair, s) - improve**2 * diff(pair, s, 2)
    at = lambda expr, degree: expand(expr).coeff(s, -degree)
    equal(at(TJ, 3) / 2, 2 * (x + y) * lam)
    equal(at(TJ, 2), j[0])
    equal(at(TJ, 1), j[1])
    equal(at(TT, 3), 0)
    equal(at(TT, 2), j[0] ** 2 / lev + 2 * improve * j[1])
    equal(at(TT, 1), j[0] * j[1] / lev + improve * j[2])
    central = 2 * at(TT, 4)
    equal(central, 1 - 48 * (x + y) ** 2 * lam**2 / lev)
    K = 2 * pi * I
    matched = cancel(
        central.subs({lam**2: -hbar * rho**2 / (4 * K**3), lev: hbar * x * y / K**3})
    )
    equal(matched, 1 + 12 * rho**2 * (x + y) ** 2 / (x * y))
    equal(matched.subs(y, x), 1 + 48 * rho**2)
    equal(matched.subs(y, -x), 1)
    print("TJ and TT poles PASS; c=1+12*rho^2*(x+y)^2/(xy); equal/opposite PASS")


if __name__ == "__main__":
    assert __debug__
    flux()
    kinetic()
    descent()
    wick()
