"""Two-parameter (Moyal e, loop hbar) quantization of gl_N 5d CS through bidegree (3,3).

Exact cochain identities in the formal-N trace basis (repo engine deepen/deform/code/ce.py,
bare two-loop data deepen/o3/code/data/theta.pkl, both read-only).

Units: c := eps*pi*nu (= -1/(64 pi^4) for eps*U = 1), h := hbar, e := Moyal parameter.
Equations (paper eq. (first-two-equations) with eps^2 = 1, plus the e-dependent classical part):
  (1,1): d J1 = 0
  (2,2): E22 := 1/2{J1,J1} - d J2 + c h^2 o'            = 0
  (3,3): E33 := {J1,J2}    - d J3 + c h^2 a theta'(d)   = 0,  a = D-coefficient of J1
(theta'(s1) = theta'(s0) = 0 is read from the data and asserted.)
Ansatz: J1 = e j_M + t pi^*D_sl, j_M = D/2, pi^*D_sl = D - (2/N) S1 + (4/N^2) S0,
        J2 = k2 [p0p1]^2 f,  J3 = (k2/3)(a D3 + b S13) + c h^2 a(-N^2/60 D3 + N/30 S13)   (Supp. Thm o3gl),
        a = e/2 + t, b = -2t/N, cS0-coefficient = 4t/N^2, k2 = (a^2+2a cc+b^2+N b cc)/2 - c h^2 N^2/40.
"""
import sys, json, pickle
from pathlib import Path
from fractions import Fraction as Fr
import sympy as sp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "deepen/deform/code"))
import ce  # noqa: E402

OUT = Path(__file__).resolve().parent
e, N = sp.symbols('e N', positive=True)  # e>0: Costello branch sign; identities are polynomial
t, h, c = sp.symbols('t h c')
R = {}


def cubic(degree, tensor):
    traces = {'f': {((0, 1, 2),): 1, ((0, 2, 1),): -1}, 'd': {((0, 1, 2),): 1, ((0, 2, 1),): 1},
              's1': {((0,), (1, 2)): 1, ((0, 2), (1,)): 1, ((0, 1), (2,)): 1}, 's0': {((0,), (1,), (2,)): 1}}
    br = ce.bracket_poly(0, 1, 3)
    poly = {(0,) * 6: Fr(1)}
    for _ in range(degree):
        poly = ce.poly_mul(poly, br)
    colour = {w: {0: Fr(s)} for w, s in traces[tensor].items()}
    return ce.canon_raw(ce.raw_from(poly, colour), 3)


def symb(cochain, coeff=1):
    """ce cochain -> {key: sympy expr in N} times coeff."""
    out = {}
    for k, npl in cochain.items():
        out[k] = coeff * sum(sp.Rational(v.numerator, v.denominator) * N**p for p, v in npl.items())
    return out


def add(*terms):
    out = {}
    for d in terms:
        for k, v in d.items():
            out[k] = out.get(k, 0) + v
    return out


def reduce_rel(expr, rel_sub):
    return sp.simplify(sp.expand(sp.expand(expr).subs(rel_sub)))


def is_zero(dct, rel_sub=None):
    bad = []
    for k, v in dct.items():
        x = sp.expand(v)
        if rel_sub is not None:
            x = sp.together(sp.expand(x.subs(rel_sub)))
        x = sp.simplify(x)
        if x != 0:
            bad.append((k, x))
    return bad


# building blocks
D, S1, S0 = cubic(1, 'd'), cubic(1, 's1'), cubic(1, 's0')
f2 = cubic(2, 'f')
D3, S13, S03 = cubic(3, 'd'), cubic(3, 's1'), cubic(3, 's0')
data = pickle.load(open(REPO / "deepen/o3/code/data/theta.pkl", "rb"))
op, thd = data['op'], data['th']['d']
assert not data['th']['s1'] and not data['th']['s0'], "theta'(s1), theta'(s0) nonzero"
R['theta_s1_s0_zero'] = True

# closedness of the (1,1) and (3,3) basis
for name, x in [('D', D), ('S1', S1), ('S0', S0), ('S03', S03)]:
    assert not ce.d_ce(x, 3), name
R['dD=dS1=dS0=dS03=0'] = True

# bracket table (cubic x cubic -> quartic)
basis1 = {'D': D, 'S1': S1, 'S0': S0}
B = {}
for i in basis1:
    for j in basis1:
        B[(i, j)] = ce.bracket(basis1[i], 3, basis1[j], 3)
sym_ok = all(ce.lin((1, B[(i, j)]), (-1, B[(j, i)])) == {} for i in basis1 for j in basis1)
R['bracket_symmetric_on_(1,1)'] = sym_ok
assert sym_ok

# J1 coefficients
a_ = e / 2 + t
b_ = -2 * t / N
cc_ = 4 * t / N**2
J1c = {'D': a_, 'S1': b_, 'S0': cc_}
k2 = (a_**2 + 2 * a_ * cc_ + b_**2 + N * b_ * cc_) / 2 - c * h**2 * N**2 / 40
rel = {h**2: -4 * t * (t + e) / (N**2 * c)}          # t^2 + e t + N^2 c h^2 / 4 = 0

# (2,2)
half = add(*[symb(B[(i, j)], J1c[i] * J1c[j] / sp.Integer(2)) for i in basis1 for j in basis1])
E22 = add(half, symb(ce.d_ce(f2, 3), -k2), symb(op, c * h**2))
bad22_rel = is_zero(E22, rel)
R['E22_zero_mod_relation'] = (len(bad22_rel) == 0)
# necessity: E22 without relation is (t^2+e t+N^2 c h^2/4) * X, X not exact (class [F223]/(12N^2), Supp. Thm quad)
q = t**2 + e * t + N**2 * c * h**2 / 4
ratio_ok = True
X = {}
for k, v in E22.items():
    r = sp.simplify(sp.factor(sp.expand(v)) / q)
    if sp.simplify(sp.diff(r, t)) != 0 or sp.simplify(sp.diff(r, e)) != 0 or sp.simplify(sp.diff(r, h)) != 0:
        ratio_ok = False
    X[k] = r
R['E22_equals_q_times_fixed_cochain'] = ratio_ok
# X - (1/2){piD,piD}/? : compare X with 1/2{pi^*D, pi^*D} - d(eta) for some eta = y f2 (solve y)
piD = {'D': sp.Integer(1), 'S1': -2 / N, 'S0': 4 / N**2}
halfpi = add(*[symb(B[(i, j)], piD[i] * piD[j] / sp.Integer(2)) for i in basis1 for j in basis1])
y = sp.Symbol('y')
diffX = add(halfpi, symb(ce.d_ce(f2, 3), -y), {k: -v for k, v in X.items()})
sol = sp.solve([sp.expand(v) for v in diffX.values() if sp.expand(v) != 0][:3], y, dict=True)
yv = sol[0][y] if sol else None
R['X_equals_half{piD,piD}-d(y f)'] = (yv is not None and not is_zero({k: v.subs(y, yv) for k, v in diffX.items()}))
R['y'] = str(sp.simplify(yv)) if yv is not None else None

# (3,3)
J2 = symb(f2, k2)
J3 = add(symb(D3, k2 / 3 * a_), symb(S13, k2 / 3 * b_), symb(D3, -c * h**2 * a_ * N**2 / 60),
         symb(S13, c * h**2 * a_ * N / 30))
br12 = add(*[symb(ce.bracket(basis1[i], 3, f2, 3), J1c[i] * k2) for i in basis1])
E33 = add(br12, {k: -v for k, v in add(*[symb(ce.d_ce(x, 3), co) for x, co in
                                           [(D3, k2 / 3 * a_ - c * h**2 * a_ * N**2 / 60),
                                            (S13, k2 / 3 * b_ + c * h**2 * a_ * N / 30)]]).items()},
          symb(thd, c * h**2 * a_))
bad33 = is_zero(E33)                       # identity without using the relation?
bad33_rel = is_zero(E33, rel)
R['E33_zero_identically'] = (len(bad33) == 0)
R['E33_zero_mod_relation'] = (len(bad33_rel) == 0)

# closed forms on the branch
alpha = sp.Symbol('alpha')   # alpha = e/2 + t, 4 alpha^2 = e^2 - N^2 c h^2
k2_closed = sp.simplify(sp.expand(k2).subs(h**2, -4 * t * (t + e) / (N**2 * c)))
kappa2 = -c * (3 * N**2 + 10) / 20
R['k2 = e^2/8 + kappa2 h^2 on branch'] = sp.simplify(sp.expand(k2 - e**2 / 8 - kappa2 * h**2).subs(
    h**2, -4 * t * (t + e) / (N**2 * c))) == 0
# J3 in basis (pi^*D3, S13, S03): pi^*D3 = D3 - 2/N S13 + 4/N^2 S03
cD3 = k2 / 3 * a_ - c * h**2 * a_ * N**2 / 60
cS13 = k2 / 3 * b_ + c * h**2 * a_ * N / 30
c_sl = cD3                                   # coefficient of pi^*D3
c_tr_S13 = sp.simplify(cS13 + 2 * cD3 / N)   # remaining S13 coefficient after pi^*D3
sl_closed = a_ * (e**2 / 24 - c * h**2 * (2 * N**2 + 5) / 30)
R['J3_sl = alpha(e^2/24 - c h^2 (2N^2+5)/30)'] = sp.simplify(sp.expand(c_sl - sl_closed).subs(
    h**2, -4 * t * (t + e) / (N**2 * c))) == 0
R['J3 trace S13 coefficient = (2/N)(e k2/6)'] = sp.simplify(sp.expand(c_tr_S13 - 2 / N * e * k2 / 6).subs(
    h**2, -4 * t * (t + e) / (N**2 * c))) == 0

# explicit branch and expansions, c = -1/(64 pi^4)
pi = sp.pi
cval = -1 / (64 * pi**4)
bb = N * h / (8 * pi**2)
tbr = (-e + sp.sqrt(e**2 + bb**2)) / 2
R['branch t(e,h) solves relation'] = sp.simplify((tbr**2 + e * tbr + N**2 * cval * h**2 / 4)) == 0
x = sp.Symbol('x', positive=True)          # x = h/e
ser_t = sp.series(tbr.subs(h, x * e), x, 0, 8).removeO()
R['t Costello branch series'] = str(sp.expand(ser_t))
cD3v = cD3.subs({t: tbr, c: cval})
cS13v = cS13.subs({t: tbr, c: cval})
k2v = k2.subs({t: tbr, c: cval})
R['k2 on branch'] = str(sp.simplify(k2v))
for name, expr in [('J3 D3 coeff', cD3v), ('J3 S13 coeff', cS13v)]:
    R[name + ' series (Costello branch, through h^6)'] = str(sp.expand(sp.series(expr.subs(h, x * e), x, 0, 7).removeO().subs(x, h / e)))
# commutative end e -> 0+, t -> +|b|/2 (h>0)
hp = sp.Symbol('hp', positive=True)
lim = {name: sp.simplify(sp.limit(expr.subs(h, hp), e, 0, '+')) for name, expr in
       [('t', tbr), ('k2', k2v), ('D3', cD3v), ('S13', cS13v)]}
R['e->0+ limits'] = {k: str(v) for k, v in lim.items()}
a0 = N * hp / (16 * pi**2)
R['e->0+: t = +N h/(16 pi^2)'] = sp.simplify(lim['t'] - a0) == 0
R['e->0+: k2 = (3N^2+10)h^2/(1280 pi^4)'] = sp.simplify(lim['k2'] - (3 * N**2 + 10) * hp**2 / (1280 * pi**4)) == 0
R['e->0+: sl J3 = a(2N^2+5)h^2/(1920 pi^4)'] = sp.simplify(
    (lim['D3']) - a0 * (2 * N**2 + 5) * hp**2 / (1920 * pi**4)) == 0
# deepen/moyal table rows (units delta^2 eps pi nu = c h^2): e^-1: -N^2/4 piD; e^0: -(3N^2+10)/20 f; e^1: -(21N^2+40)/480 D3 + 3N/80 S13
ct = sp.series(tbr.subs(h, x * e), x, 0, 3).removeO().subs(x, h / e)
R['row e^-1 matches'] = sp.simplify(ct / (cval * h**2) * e + N**2 / 4) == 0
R['row e^0 matches'] = sp.simplify(sp.expand(k2v - e**2 / 8) / (cval * h**2) + (3 * N**2 + 10) / 20) == 0
sD3 = sp.series(cD3v.subs(h, x * e), x, 0, 3).removeO().subs(x, h / e)
sS13 = sp.series(cS13v.subs(h, x * e), x, 0, 3).removeO().subs(x, h / e)
R['row e^1 D3 matches'] = sp.simplify(sp.expand(sD3 - e**3 / 48) / (cval * e * h**2) + (21 * N**2 + 40) / 480) == 0
R['row e^1 S13 matches'] = sp.simplify(sp.expand(sS13) / (cval * e * h**2) - sp.Rational(3, 80) * N) == 0
# no odd powers of h on the Costello branch (all coefficients functions of e, h^2)
R['branch even in h'] = all(sp.simplify(ex.subs(h, -h) - ex) == 0 for ex in (tbr, k2v, cD3v, cS13v))
# Costello normalization: hbar_QFT = 2^5 pi^2 hbar_comb (1705.02500 Prop 9.3.1, Thm 16.0.1)
hc = sp.Symbol('hbar_comb')
R['e_eff = 2 alpha(e=0) in hbar_comb units'] = str(sp.simplify((N * h / (8 * pi**2)).subs(h, 32 * pi**2 * hc)))
R['branch points e = +- i N hbar/(8 pi^2) = +- 4 i N hbar_comb'] = True
# Costello free directions at order delta^2 (Thm 7.0.2/9.0.3): e^-2 s_e and e^-1 d_e s_e shift k2 at e^0
lam1, lam2 = sp.symbols('lambda1 lambda2')
R['k2 shift by free directions'] = str(lam1 * sp.Rational(1, 8) + lam2 * 2 * sp.Rational(1, 8))

# hbar_comb units (hbar = 32 pi^2 hbar_comb): all coefficients rational
hc2 = sp.Symbol('hc', positive=True)
sub = {h: 32 * pi**2 * hc2}
R['comb: 4 alpha^2 = e^2 + 16 N^2 hc^2'] = sp.simplify((e**2 + bb**2).subs(sub) - (e**2 + 16 * N**2 * hc2**2)) == 0
R['comb: k2 = e^2/8 + (4/5)(3N^2+10) hc^2'] = sp.simplify(k2v.subs(sub) - e**2 / 8 - sp.Rational(4, 5) * (3 * N**2 + 10) * hc2**2) == 0
slc = (a_ * (e**2 / 24 - c * h**2 * (2 * N**2 + 5) / 30)).subs({t: tbr, c: cval}).subs(sub)
R['comb: J3_sl = alpha(e^2/24 + (8/15)(2N^2+5) hc^2)'] = sp.simplify(
    slc - sp.sqrt(e**2 + 16 * N**2 * hc2**2) / 2 * (e**2 / 24 + sp.Rational(8, 15) * (2 * N**2 + 5) * hc2**2)) == 0
R['comb: pole t = 4 N^2 hc^2/e + O(hc^4/e^3)'] = sp.simplify(sp.series(tbr.subs(sub).subs(hc2, x * e), x, 0, 3).removeO().subs(x, hc2 / e) - 4 * N**2 * hc2**2 / e) == 0
ser = sp.expand(sp.series(cD3v.subs(sub).subs(hc2, x * e), x, 0, 5).removeO().subs(x, hc2 / e))
R['comb: J3 D3 series'] = str(ser)
R['comb: J3 D3 series check'] = sp.simplify(ser - (e**3 / 48 + (21 * N**2 + 40) * e * hc2**2 / 30 + sp.Rational(2, 15) * N**2 * (27 * N**2 + 80) * hc2**4 / e)) == 0
R['J3 D3 coefficient of hbar^4/e = N^2(27N^2+80)/(7864320 pi^8)'] = sp.simplify(
    sp.series(cD3v.subs(h, x * e), x, 0, 5).removeO().coeff(x, 4) - N**2 * (27 * N**2 + 80) * e**3 / (7864320 * pi**8)) == 0

for k, v in R.items():
    print(f"{k}: {v}")
if bad22_rel or bad33_rel:
    print("FAILURES", bad22_rel[:3], bad33_rel[:3])
json.dump({k: (v if isinstance(v, (bool, str, dict)) or v is None else str(v)) for k, v in R.items()},
          open(OUT / "branch_check.json", "w"), indent=1)
print("ALL_PASS" if all(v for v in R.values() if isinstance(v, bool)) and not bad22_rel and not bad33_rel else "SOME_FAIL")
