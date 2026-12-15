#!/usr/bin/env python3
"""Wang 2401.08113v4 proof formulas (Lemma 5 Gaussian, Thm 6 Gaussian and power counting) and Wang-Williams 2407.08667v3 (44), Def 3.3 flux.

Rows: Wang 18 (Lemma 5 proof), 26 (Thm 6 proof), 27 (Thm 6 power counting); WW 13 (Lemma 3.12 (44)), WW 8 (Def 3.3 normalization, support only).
Gaussian integrals are done directly in real coordinates w = x + i y with Lebesgue measure dx dy (the paper's prefactors
(2 pi)^{d(|V|-1)} correspond to this measure: (1/2pi) int e^{-|w|^2/2} dx dy = 1).
"""
import itertools
import sys
sys.dont_write_bytecode = True
import sympy as sp

CHK = {}
OUT = []


def out(s):
    OUT.append(s)


I = sp.I


def gauss_int(expr, xs):
    """int over R^n of expr (polynomial x exp(quadratic)) in the real variables xs, iterated exact integration."""
    r = expr
    for x in xs:
        r = sp.integrate(r, (x, -sp.oo, sp.oo), conds='none')
        r = sp.simplify(r)
    return r


def apply_exp(op, f, vars_, order):
    """exp(op) f for a first/second-order constant-coefficient differential operator op(g) on polynomials; truncated at order."""
    tot = 0
    term = f
    for n in range(order + 1):
        tot += term / sp.factorial(n)
        term = sp.expand(op(term))
    return sp.expand(tot)


# ------------------------------------------------------------------ Wang row 18: Lemma 5 proof, d = 1, one relative vertex
x, y = sp.symbols('x y', real=True)
k, kb = sp.symbols('k kb')
mu = sp.symbols('mu', positive=True)          # (M^{-1}) for |V| - 1 = 1
W, Wb = sp.symbols('W Wb')                     # formal w, wbar for the differential operators
w_ = x + I * y
wb_ = x - I * y
ok18c = True
ok18p = True
rows18 = []
for f in (sp.Integer(1), Wb, Wb ** 2, W * Wb, W * Wb ** 2):
    integrand = sp.exp(-w_ * wb_ / 2 + w_ * k - wb_ * mu * kb) * f.subs({W: w_, Wb: wb_})
    lhs = gauss_int(sp.expand(integrand), [x, y]) / (2 * sp.pi)
    lhs = sp.simplify(lhs.replace(sp.erfc, lambda z_: 1 - sp.erf(z_)))       # erf + erfc = 1
    # computed: exp(2 d_W d_Wb + 2 k d_Wb - 2 mu kb d_W) f |_0 x exp(-2 mu k kb)
    opc = lambda g: 2 * sp.diff(g, W, Wb) + 2 * k * sp.diff(g, Wb) - 2 * mu * kb * sp.diff(g, W)
    comp = apply_exp(opc, f, [W, Wb], 6).subs({W: 0, Wb: 0}) * sp.exp(-2 * mu * k * kb)
    # printed: exp(1/2 sum (d_W d_Wb + k d_Wb - kb d_W) - 1/2 k M^{-1} kb) P |_0
    opp = lambda g: sp.Rational(1, 2) * (sp.diff(g, W, Wb) + k * sp.diff(g, Wb) - kb * sp.diff(g, W))
    prin = apply_exp(opp, f, [W, Wb], 6).subs({W: 0, Wb: 0}) * sp.exp(-mu * k * kb / 2)
    c_ok = sp.simplify(lhs - comp) == 0
    p_ok = sp.simplify(lhs - prin) == 0
    ok18c &= c_ok
    ok18p &= p_ok
    rows18.append("%s: int = %s, computed %s, printed %s" % (f, sp.factor(lhs), c_ok, p_ok))
CHK['W18 computed form'] = ok18c
CHK['W18 printed form fails (recorded)'] = not ok18p
out("(Wang row 18) Lemma 5 proof, d = 1, |V|-1 = 1, M^{-1} = mu, measure dx dy: (1/2pi) int exp(-w wb/2 + w k - wb mu kb) f = "
    "exp(2 d_w d_wb + 2 k d_wb - 2 mu kb d_w - 2 k mu kb) f|_0 (P(wb) -> P(2k)), for f in {1, wb, wb^2, w wb, w wb^2}: %s; printed "
    "exp(1/2(d_w d_wb + k d_wb - kb d_w) - 1/2 k M^{-1} kb) f|_0 (P(wb) -> P(k/2)) holds: %s (FAIL recorded); %s"
    % (ok18c, ok18p, "; ".join(rows18)))

# ------------------------------------------------------------------ Wang row 26: Thm 6 proof Gaussian with M(xi), rho; d = 1, |V|-1 = 2
x1, y1, x2, y2 = sp.symbols('x1 y1 x2 y2', real=True)
rho = sp.symbols('rho', positive=True)
Mm = sp.Matrix([[2, -1], [-1, 3]])            # positive definite, M(xi) of a 3-vertex graph with xi-weights (any SPD works)
Mi = Mm.inv()
ws = [x1 + I * y1, x2 + I * y2]
wbs = [x1 - I * y1, x2 - I * y2]
quad = sum(ws[i] * Mm[i, j] * wbs[j] for i in range(2) for j in range(2))
W1, W2, B1, B2 = sp.symbols('W1 W2 B1 B2')
Wf, Bf = [W1, W2], [B1, B2]
ok26c = True
ok26p = True
rows26 = []
for f in (sp.Integer(1), W1 * B2, W1 * B1 * W2 * B2, W2 * B2 * B1 * W1 + W1 * B1):
    integrand = sp.exp(-sp.expand(quad) / (2 * rho)) * f.subs({W1: ws[0], W2: ws[1], B1: wbs[0], B2: wbs[1]})
    lhs = sp.simplify(gauss_int(sp.expand(integrand), [x1, x2, y1, y2]))
    pref = (2 * sp.pi * rho) ** 2 / Mm.det()
    opc = lambda g: 2 * rho * sum(Mi[i, j] * sp.diff(g, Wf[i], Bf[j]) for i in range(2) for j in range(2))
    opp = lambda g: rho / 2 * sum(Mm[i, j] * sp.diff(g, Wf[i], Bf[j]) for i in range(2) for j in range(2))
    comp = pref * apply_exp(opc, f, Wf + Bf, 4).subs({W1: 0, W2: 0, B1: 0, B2: 0})
    prin = pref * apply_exp(opp, f, Wf + Bf, 4).subs({W1: 0, W2: 0, B1: 0, B2: 0})
    c_ok = sp.simplify(lhs - comp) == 0
    p_ok = sp.simplify(lhs - prin) == 0
    ok26c &= c_ok
    ok26p &= p_ok
    rows26.append("%s: %s / pref, computed %s, printed %s" % (f, sp.simplify(lhs / pref), c_ok, p_ok))
CHK['W26 computed 2 rho M^-1'] = ok26c
CHK['W26 printed rho/2 M fails (recorded)'] = not ok26p
out("(Wang row 26) Thm 6 proof, d = 1, two relative vertices, M = [[2,-1],[-1,3]]: int exp(-(1/2rho) w M wb) f dxdy = (2 pi rho)^2 det(M)^-1 "
    "exp(2 rho sum (M^-1)^{ij} d_wi d_wbj) f|_0: %s; printed operator (rho/2) sum M_ij d_wi d_wbj: %s (FAIL recorded); %s"
    % (ok26c, ok26p, "; ".join(rows26)))

# ------------------------------------------------------------------ Wang row 27: power counting with m components


def reduced_laplacian(nv, edges, ts):
    Mx = sp.zeros(nv - 1, nv - 1)
    for (h, tl), te in zip(edges, ts):
        r = [0] * nv
        r[h] += 1
        r[tl] -= 1
        for i in range(nv - 1):
            for j in range(nv - 1):
                Mx[i, j] += sp.Rational(r[i] * r[j]) / te
    return Mx


ok27 = True
rows27 = []
cases = [(4, [(0, 1), (2, 3)], 2), (5, [(0, 1), (1, 2), (2, 0), (3, 4)], 2), (6, [(0, 1), (2, 3), (4, 5)], 3),
         (5, [(0, 1), (1, 2), (2, 0), (0, 1), (3, 4), (3, 4)], 2), (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)], 1)]
for nv, edges, m in cases:
    ts = [sp.Rational(p, 7) for p in (2, 3, 5, 11, 13, 17)[:len(edges)]]
    Mx = reduced_laplacian(nv, edges, ts)
    rk = Mx.rank()
    ok27 &= rk == nv - m
    rows27.append("|V|=%d, m=%d: rank M = %d" % (nv, m, rk))
dV, dE, dd, mm, Sn = sp.symbols('V E d m Sn', integer=True)
expo = (dd * dV - dd * dE - mm * dd - Sn) + (Sn + dE - 1)
ok27 &= sp.expand(expo - (dd * dV - (dd - 1) * dE - mm * dd - 1)) == 0
ok27 &= sp.expand((dd * dV - (dd - 1) * dE - mm * dd - 1) - (dd * dV - (dd - 1) * dE - mm * (dd + 1)) - (mm - 1)) == 0
CHK['W27'] = ok27
out("(Wang row 27) reduced Laplacian of a graph with m components has rank |V|-m (Gaussian over d(|V|-m) complex directions: "
    "(2 pi rho)^{d(|V|-m)}, prefactor (2 pi)^{d(|V|-m)}): %s; rho^{d|V|-d|E|-md-Sum n} x rho^l with l >= Sum n + |E| - 1 gives exponent "
    ">= d|V|-(d-1)|E|-md-1, which exceeds d|V|-(d-1)|E|-m(d+1) by m-1 >= 0: %s" % ("; ".join(rows27), ok27))

# ------------------------------------------------------------------ WW row 13: (44) Euler contraction of P_t


def ww_euler(d, dp, weights):
    """iota_E (d^d u d^{d'} v), u = (zb - wb)/(2t), v = (x - y)/(2 sqrt t); E = a t d_t + b (zb d_zb + wb d_wb) + c (x d_x + y d_y)."""
    t = sp.symbols('t', positive=True)
    zb = sp.symbols('zb1:%d' % (d + 1))
    wb = sp.symbols('wb1:%d' % (d + 1))
    xs = sp.symbols('x1:%d' % (dp + 1))
    ys = sp.symbols('y1:%d' % (dp + 1))
    coords = [t] + list(zb) + list(wb) + list(xs) + list(ys)
    a, b, c = weights
    E = [a * t] + [b * v for v in zb] + [b * v for v in wb] + [c * v for v in xs] + [c * v for v in ys]
    funcs = [(zb[i] - wb[i]) / (2 * t) for i in range(d)] + [(xs[j] - ys[j]) / (2 * sp.sqrt(t)) for j in range(dp)]
    ones = [{(ci,): sp.diff(fn, cv) for ci, cv in enumerate(coords) if sp.diff(fn, cv) != 0} for fn in funcs]
    form = {(): sp.Integer(1)}
    for o in ones:
        new = {}
        for key, cf in form.items():
            for (ci,), cv in o.items():
                if ci in key:
                    continue
                seq = list(key) + [ci]
                sgn = (-1) ** sum(1 for q in key if q > ci)
                kk = tuple(sorted(seq))
                new[kk] = new.get(kk, 0) + sgn * cf * cv
        form = {kk: v for kk, v in new.items() if sp.simplify(v) != 0}
    res = {}
    for key, cf in form.items():
        for pos, ci in enumerate(key):
            kk = key[:pos] + key[pos + 1:]
            res[kk] = res.get(kk, 0) + (-1) ** pos * E[ci] * cf
    return {kk: sp.simplify(v) for kk, v in res.items() if sp.simplify(v) != 0}


rows13 = []
ok13 = True
for d, dp in ((1, 0), (2, 0), (1, 1), (2, 1), (1, 2)):
    printed = ww_euler(d, dp, (1, 1, 1))
    corrected = ww_euler(d, dp, (1, 1, sp.Rational(1, 2)))
    ok13 &= corrected == {}
    ok13 &= (printed == {}) == (dp == 0)
    rows13.append("(d,d')=(%d,%d): printed %s, weight 1/2 on Eu_x, Eu_y %s" % (d, dp, 'zero' if printed == {} else 'nonzero', 'zero' if corrected == {} else 'nonzero'))
CHK['WW13 printed fails for d>0 (recorded), corrected zero'] = ok13
out("(WW row 13) (44): iota_{Eu_t + Eu_zb + Eu_wb + Eu_x + Eu_y} P_t, P_t = pi^-a e^{..} d^d u d^{d'} v, u = (zb-wb)/(2t), v = (x-y)/(2 sqrt t): "
    "%s; iota_E dv_j = v_j/2 for E as printed, so (44) holds only for d' = 0; it holds for all d, d' with Eu_t + Eu_zb + Eu_wb + (1/2)(Eu_x + Eu_y) "
    "(FAIL recorded): %s" % ("; ".join(rows13), ok13))

# ------------------------------------------------------------------ WW row 8: Def 3.3 normalization (support only)
a_ = sp.symbols('a', positive=True)
dsym, dpsym = sp.symbols('d dp', positive=True, integer=True)
# V = 2 sum zb d_zb + sum x d_x: real divergence 2d + d' = 2a; V(R') = 2R' for R' = 2|z|^2 + |x|^2; d(R'^-a iota_V vol) = (2a - 2a)(..) = 0
vol_ell = sp.pi ** a_ / sp.gamma(a_ + 1) * 2 ** (-dsym)                     # vol{R' <= 1} in R^{2d+d'}, a = d + d'/2
flux = sp.simplify(2 ** dsym * sp.gamma(a_) / sp.pi ** a_ * 2 * a_ * vol_ell)
CHK['WW8 flux'] = sp.simplify(flux - 2) == 0
out("(WW row 8) closed form R'^-a iota_V(d^d zb d^{d'} x), V = 2 zb d_zb + x d_x (div V = 2a, V(R') = 2R'); flux of P~ through R' = 1 with "
    "d^d z d^d zb d^{d'} x = kappa dLeb: 2^d Gamma(a) pi^-a x 2a vol{R'<=1} x kappa = %s kappa (Wang Def 2, d' = 0: kappa); (34) does not fix kappa" % flux)

for ln in OUT:
    print(ln)
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT Wang/WW proof formulas: W18 Gaussian FAIL recorded (exp(2..), P(2k)); W26 FAIL recorded (2 rho M^-1, not rho/2 M); W27 PASS; "
      "WW13 (44) FAIL recorded for d' > 0 (weight 1/2 on Eu_x, Eu_y); WW8 flux 2 kappa; replay %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
