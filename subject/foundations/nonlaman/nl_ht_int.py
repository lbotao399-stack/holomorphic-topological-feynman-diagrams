r"""(1,1), k = 2: reduction of position amplitudes to densities on the Schwinger simplex.

Omega^pos = pref * e^{expo} * form,  expo = -S(t)(z zb + u^2) + z h(t; lam)  (mode 'both').
E' homogeneity (checked): coefficient c(t) of zb^a u^b (any z, lam) in the dt^N ^ [dzb | du | 1] component satisfies
    c(rho t) = rho^{-N - w - a - b/2} c(t),   w = 1 (dzb), 1/2 (du), 0 (0-form),
hence with t = rho s, s in Delta = {sum s = 1},  d^N t = rho^{N-1} d rho d sigma,  d sigma = ds_0..ds_{N-2}:
    int_{R^N_{>0}} c(t) e^{-S(t) r^2} d^N t = Gamma(p) r^{-2p} int_Delta c(s) S(s)^{-p} d sigma,   p = w + a + b/2.
S^2 (unit sphere, outward orientation, area form dA):  (dz ^ (f1 dzb + f2 du))|_{S^2} = (-2 i u f1 + i z f2) dA,
    int_{S^2} x1^p x2^q u^b dA = 2 G((p+1)/2) G((q+1)/2) G((b+1)/2) / G((p+q+b+3)/2)  (p, q, b even).
Bulk density (mode 'bulk', root fixed at 0, kappa = 0): D(t) = (-1)^{N-1} t_{N-1}^{-1} [Omega]_{dt_0..dt_{N-2}},
    K^pos = int_Delta D d sigma  (= varsigma^ext K_Gamma of htk).
"""
import sympy as sp

from nl_ht_graphs import build, z, zb, u


def lam_monomials(vars_, deg):
    from itertools import combinations_with_replacement
    out = []
    for combo in combinations_with_replacement(vars_, deg):
        m = sp.Integer(1)
        for v in combo:
            m *= v
        out.append(m)
    return out


def s2_moment(c, a, b):
    """int_{S^2} z^c zb^a u^b dA, exact."""
    x1, x2 = sp.symbols("x1 x2")
    poly = sp.Poly(sp.expand((x1 + sp.I * x2) ** c * (x1 - sp.I * x2) ** a), x1, x2)
    tot = 0
    for (p, q), coef in poly.terms():
        if p % 2 or q % 2 or b % 2:
            continue
        tot += coef * 2 * sp.gamma(sp.Rational(p + 1, 2)) * sp.gamma(sp.Rational(q + 1, 2)) * \
            sp.gamma(sp.Rational(b + 1, 2)) / sp.gamma(sp.Rational(p + q + b + 3, 2))
    return sp.simplify(tot)


def split_expo(Bd):
    """expo = -S (z zb + u^2) + z h  (mode both).  Returns (S, h)."""
    ex = sp.expand(Bd["expo"])
    S = -sp.together(ex.coeff(z).coeff(zb))
    h = sp.together(ex.coeff(z).subs(zb, 0))
    rest = sp.simplify(ex - (-S * (z * zb + u ** 2) + z * h))
    assert rest == 0, rest
    return S, h


def position_terms(Bd, mask_bits, w, lamdeg, lamvars):
    """Top-dt component with dX bits mask_bits.  Returns list of (lam_monomial, a, b, c_z, coef(t)) with
    zb^a u^b z^{c_z} lam_monomial * coef(t) * e^{-S(t) r^2}  the integrand of int d^N t."""
    N = Bd["N"]
    mask = (1 << N) - 1
    for bit in mask_bits:
        mask |= 1 << bit
    f = Bd["form"].get(mask, 0)
    if f == 0:
        return [], None
    S, h = split_expo(Bd)
    fn, fd = sp.fraction(sp.together(f))
    hn, hd = sp.fraction(sp.together(h))
    num = sp.Integer(0)
    for k in range(lamdeg + 1):     # f e^{z h}, truncated: common denominator fd hd^lamdeg
        num += sp.expand(fn * (z * hn) ** k * hd ** (lamdeg - k)) / sp.factorial(k)
    num = sp.expand(num)
    den = fd * hd ** lamdeg
    gens = [zb, u, z] + list(lamvars)
    P = sp.Poly(num, *gens)
    out = []
    for mon, coef in P.terms():
        a, b, cz = mon[0], mon[1], mon[2]
        lm = sp.Integer(1)
        for v, k in zip(lamvars, mon[3:]):
            lm *= v ** k
        if sum(mon[3:]) != lamdeg:
            continue
        out.append((lm, a, b, cz, Bd["pref"] * coef / den))
    return out, S


def bulk_density(Bd):
    N = Bd["N"]
    mask = ((1 << N) - 1) & ~(1 << (N - 1))
    f = Bd["form"].get(mask, 0)
    return sp.together((-1) ** (N - 1) * Bd["pref"] * f / Bd["t"][N - 1])
