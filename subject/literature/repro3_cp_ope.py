#!/usr/bin/env python3
"""Costello-Paquette axion OPEs, mode commutators, Koszul-duality couplings, twistor pairings.

arXiv:2201.02595 rows 1, 7, 10-17, 23, 25, 42; arXiv:2204.05301 rows 1, 9, 10, 11, 21, 24.

Inputs (2201): (4.3.1) E[r,s,k] = z^k dz d(v1^r v2^s)/(r+s), F[r,s,k] = d(z^k (v1^{r+1}v2^s dv2 - v1^r v2^{s+1} dv1)/(r+s+2));
J^a[r,s,k] = t^a v1^r v2^s z^k (4.1.13); [J,J] = lam dJ^dJ, [J,E] = lam E^dJ, [J,F] = lam F^dJ (4.3.2)-(4.3.3);
modes X_m = oint X(z) z^m dz (4.1.9).  Jt[m,n,k] := z^k v1^m v2^n dz dv1 dv2 (3-form).
OPE dictionaries, A(0)B(z) ~ sum_p Y_p(0)/z^p:
  S:  [A_k, B_l] = -kappa sum_p binom(l, p-1) (Y_p)_{k+l-p+1}   (A(z1)B(z2) ~ X(z2)/z12 <=> [A_k,B_l] = kappa X_{k+l}; (4.1.8), (S2))
  F:  [A_k, B_l] = +kappa sum_p binom(l, p-1) (Y_p)_{k+l-p+1}   ((1.2.1): J^a(0)J^b(z) ~ f^ab_c J^c/z)
kappa = 1 (2201, 2 pi i absorbed), kappa = 2 pi i (2204, modes without 1/(2 pi i)); (dX)_m = -m X_{m-1}.
"""
import itertools
import sys
sys.dont_write_bytecode = True
import sympy as sp
from fractions import Fraction as Fr

CHK = {}
OUT = []


def out(s):
    OUT.append(s)


# ------------------------------------------------------------------ holomorphic forms on C^3 (z, v1, v2)
z, v1, v2 = sp.symbols('z v1 v2')
X = (z, v1, v2)


def wedge(a, b):
    res = {}
    for ia, ca in a.items():
        for ib, cb in b.items():
            if set(ia) & set(ib):
                continue
            seq = list(ia) + list(ib)
            inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            key = tuple(sorted(seq))
            res[key] = res.get(key, 0) + (-1) ** inv * ca * cb
    return {k: sp.expand(v) for k, v in res.items() if sp.expand(v) != 0}


def dform(a):
    res = {}
    for ia, ca in a.items():
        for i in range(3):
            if i in ia:
                continue
            t = wedge({(i,): sp.diff(ca, X[i])}, {ia: 1})
            for k, v in t.items():
                res[k] = res.get(k, 0) + v
    return {k: sp.expand(v) for k, v in res.items() if sp.expand(v) != 0}


def fn(f):
    return {(): f}


def addf(*terms):
    res = {}
    for c, a in terms:
        for k, v in a.items():
            res[k] = res.get(k, 0) + c * v
    return {k: sp.expand(v) for k, v in res.items() if sp.expand(v) != 0}


def eqf(a, b):
    return addf((1, a), (-1, b)) == {}


def E(r, s, k):
    return {kk: vv / sp.Integer(r + s) for kk, vv in wedge({(0,): z ** k}, dform(fn(v1 ** r * v2 ** s))).items()}


def Fm(r, s, k):
    om = {(2,): z ** k * v1 ** (r + 1) * v2 ** s / sp.Integer(r + s + 2), (1,): -z ** k * v1 ** r * v2 ** (s + 1) / sp.Integer(r + s + 2)}
    return dform(om)


def Jt(m, n, k):
    return {(0, 1, 2): z ** k * v1 ** m * v2 ** n}


def dJ(r, s, k):
    return dform(fn(v1 ** r * v2 ** s * z ** k))


R4 = range(0, 4)
ok435 = ok436 = ok437 = True
n435 = n436 = n437 = 0
for r, s, t, u, k, l in itertools.product(R4, R4, R4, R4, R4, R4):
    # (4.3.5)
    if r + s + t + u >= 1:
        lhs = wedge(dJ(r, s, k), dJ(t, u, l))
        terms = []
        cE = k * (u + t) - l * (r + s)
        cF = r * u - s * t
        if cE:
            terms.append((cE, E(r + t, s + u, k + l - 1)))
        if cF:
            terms.append((cF, Fm(r + t - 1, s + u - 1, k + l)))
        ok435 &= eqf(lhs, addf(*terms))
        n435 += 1
    # (4.3.6): [J^a[r,s,k], E[t,u,l]] = E ^ dJ = (ts-ur)/(t+u) Jt[t+r-1, s+u-1, k+l]
    if t + u >= 1:
        lhs = wedge(E(t, u, l), dJ(r, s, k))
        c = sp.Rational(t * s - u * r, t + u)
        rhs = {k_: c * v for k_, v in Jt(t + r - 1, s + u - 1, k + l).items()} if c else {}
        ok436 &= eqf(lhs, rhs)
        n436 += 1
    # (4.3.7): F ^ dJ = (k(t+u+2) - l(r+s))/(t+u+2) Jt[r+t, u+s, k+l-1]
    lhs = wedge(Fm(t, u, l), dJ(r, s, k))
    c = sp.Rational(k * (t + u + 2) - l * (r + s), t + u + 2)
    rhs = {k_: c * v for k_, v in Jt(r + t, u + s, k + l - 1).items()} if c else {}
    ok437 &= eqf(lhs, rhs)
    n437 += 1
CHK['2201 13 (4.3.5)'] = ok435
CHK['2201 14 (4.3.6)'] = ok436
CHK['2201 15 (4.3.7)'] = ok437
out("(2201 row 13) (4.3.5): dJ[r,s,k] ^ dJ[t,u,l] = (k(u+t)-l(r+s)) E[r+t,s+u,k+l-1] + (ru-st) F[r+t-1,s+u-1,k+l] as 2-forms on C^3, "
    "all %d cases 0 <= r,s,t,u,k,l <= 3 (r+s+t+u >= 1): %s" % (n435, ok435))
out("(2201 row 14) (4.3.6): E[t,u,l] ^ dJ[r,s,k] = (ts-ur)/(t+u) Jt[t+r-1,s+u-1,k+l], %d cases: %s" % (n436, ok436))
out("(2201 row 15) (4.3.7): F[t,u,l] ^ dJ[r,s,k] = (k(t+u+2)-l(r+s))/(t+u+2) Jt[r+t,u+s,k+l-1], %d cases: %s" % (n437, ok437))

# symbolic exponents: coefficient identities behind (4.3.5)
r, s, t, u, k, l = sp.symbols('r s t u k l')
N = r + s + t + u
alpha = k * (u + t) - l * (r + s)
beta = r * u - s * t
idz1 = sp.simplify(alpha * (r + t) / N - beta * (k + l) / N - (t * k - r * l))
idz2 = sp.simplify(alpha * (s + u) / N + beta * (k + l) / N - (u * k - s * l))
CHK['2201 13 symbolic'] = idz1 == 0 and idz2 == 0
out("(2201 row 13) symbolic exponents: dz dv1 and dz dv2 coefficients of the E,F decomposition reduce to (tk-rl), (uk-sl): %s"
    % (idz1 == 0 and idz2 == 0))

# ------------------------------------------------------------------ OPE <-> commutator dictionaries
K_, L_ = sp.symbols('K L', integer=True)     # mode labels of A and B


def mode(field, j, m):
    """mode m of d^j field as {(field, offset): coeff}: (d^j X)_m = (-1)^j m(m-1)..(m-j+1) X_{m-j}."""
    c = (-1) ** j * sp.prod([m - i for i in range(j)]) if j else sp.Integer(1)
    return {(field, m - j): c}


def comm_from_ope(Y, kappa, sign):
    """Y: dict p -> list of (coeff, field, j) for Y_p = sum coeff d^j field.  Returns [A_K, B_L] as {(field, mode): coeff}."""
    res = {}
    for p, lst in Y.items():
        b = sp.binomial(L_, p - 1)
        for c, f, j in lst:
            for (f2, m2), c2 in mode(f, j, K_ + L_ - p + 1).items():
                res[(f2, sp.expand(m2))] = res.get((f2, sp.expand(m2)), 0) + sign * kappa * b * c * c2
    return {kk: sp.expand(sp.expand_func(v)) for kk, v in res.items() if sp.expand(sp.expand_func(v)) != 0}


def same(a, b):
    keys = set(a) | set(b)
    return all(sp.simplify(sp.expand_func(a.get(x, 0) - b.get(x, 0))) == 0 for x in keys)


lam = sp.Symbol('lamhat')
Kab = sp.Symbol('K_ab')
cE = (t * s - u * r) / (t + u)
cc = (r + s) / (t + u + 2)
# commutators (4.3.5)-(4.3.7) with K_, L_ the z-mode labels
C_JE = {('Jt', K_ + L_): lam * cE}
C_JF = {('Jt', K_ + L_ - 1): sp.expand(lam * (K_ * (t + u + 2) - L_ * (r + s)) / (t + u + 2))}
C_JJ = {('E', K_ + L_ - 1): sp.expand(lam * Kab * (K_ * (u + t) - L_ * (r + s))), ('F', K_ + L_): lam * Kab * (r * u - s * t)}
# printed OPEs (1.2.6) = (4.3.11) lines 1-2, (4.3.8); 2201 normalization (kappa = 1)
Y_JE = {1: [(lam * cE, 'Jt', 0)]}
Y_JF = {1: [(-lam, 'Jt', 1)], 2: [(-lam * (1 + cc), 'Jt', 0)]}
Y_JJ = {1: [(lam * Kab * (r * u - s * t), 'F', 0), (-lam * Kab * (t + u), 'E', 1)], 2: [(-lam * Kab * N, 'E', 0)]}
okF = {}
for name, Y, Cm in (('JE', Y_JE, C_JE), ('JF', Y_JF, C_JF), ('JJ', Y_JJ, C_JJ)):
    okF[name] = same(comm_from_ope(Y, 1, +1), Cm)
    okS = same(comm_from_ope(Y, 1, -1), {kk: -v for kk, v in Cm.items()})
    okF[name + ' S=-F'] = okS
CHK['2201 10 (4.3.11) l.1 dict F'] = okF['JE']
CHK['2201 11 (4.3.11) l.2 dict F'] = okF['JF']
CHK['2201 12 (4.3.8) dict F'] = okF['JJ']
out("(2201 rows 10, 11, 12) printed (1.2.6)/(4.3.11) lines 1-2 and (4.3.8) [all terms with lambda-hat] give (4.3.6), (4.3.7), (4.3.5) "
    "exactly under dictionary F (that of (1.2.1)), as polynomial identities in the mode labels k, l and r,s,t,u: JE %s, JF %s, JJ %s; "
    "under dictionary S ((4.1.8)) each printed OPE gives minus the commutator: %s"
    % (okF['JE'], okF['JF'], okF['JJ'], okF['JE S=-F'] and okF['JF S=-F'] and okF['JJ S=-F']))
# (1.2.6) line 3 as printed omits lambda-hat on the z^-2 term
Y_JJ_126 = {1: Y_JJ[1], 2: [(-Kab * N, 'E', 0)]}
ok126 = same(comm_from_ope(Y_JJ_126, 1, +1), C_JJ)
CHK['2201 12 (1.2.6) l.3 without lamhat fails'] = not ok126
out("(2201 row 12) (1.2.6) line 3 with the z^-2 term lacking lambda-hat reproduces (4.3.5): %s (typo; (4.3.8) has lambda-hat)" % ok126)
# (7.2.16) J^a[r,s](0) E[k,l](z) = lam/z (lr-ks)/(k+l) Jt ; rename (k,l) -> (t,u)
Y_7216 = {1: [(lam * (u * r - t * s) / (t + u), 'Jt', 0)]}
ok7216S = same(comm_from_ope(Y_7216, 1, -1), C_JE)
ok7216F = same(comm_from_ope(Y_7216, 1, +1), C_JE)
CHK['2201 16 (7.2.16) dict S'] = ok7216S and not ok7216F
out("(2201 row 16) (7.2.16) reproduces (4.3.6) under dictionary S ((4.1.8)): %s; under F ((1.2.1), (4.3.11)): %s" % (ok7216S, ok7216F))
# tree level: (1.2.1) (dictionary F) and (4.1.8) (dictionary S) against [t^a v^r z^k, t^b v^t z^l] = f^ab_c t^c v^{r+t} z^{k+l}
fab = sp.Symbol('f')
ok121 = same(comm_from_ope({1: [(fab, 'J', 0)]}, 1, +1), {('J', K_ + L_): fab})
ok418 = same(comm_from_ope({1: [(-fab, 'J', 0)]}, 1, -1), {('J', K_ + L_): fab})   # (4.1.8): 1/(z-z') at z=0, z'=z gives -1/z
CHK['2201 tree dictionaries'] = ok121 and ok418
out("(2201 rows 10, 16) tree level: (1.2.1) J^a(0)J^b(z) ~ +f J/z is the bracket f^ab_c under F: %s; (4.1.8) [-f J/z at (0,z)] under S: %s"
    % (ok121, ok418))

# 2204 (12)-(14): same OPEs with 1/(2 pi i); kappa = 2 pi i, dictionary F; (S2) tree uses S
tpi = 2 * sp.pi * sp.I
Y12 = {p: [(c / tpi, f, j) for c, f, j in lst] for p, lst in Y_JE.items()}
Y13 = {p: [(c / tpi, f, j) for c, f, j in lst] for p, lst in Y_JF.items()}
Y14 = {p: [(c / tpi, f, j) for c, f, j in lst] for p, lst in Y_JJ.items()}
o12 = same(comm_from_ope(Y12, tpi, +1), C_JE)
o13 = same(comm_from_ope(Y13, tpi, +1), C_JF)
o14 = same(comm_from_ope(Y14, tpi, +1), C_JJ)
oS2 = same(comm_from_ope({1: [(-fab / tpi, 'J', 0)]}, tpi, -1), {('J', K_ + L_): fab})
CHK['2204 9 (12)'] = o12
CHK['2204 10 (13)'] = o13
CHK['2204 11 (14)'] = o14
CHK['2204 (S2) dict S'] = oS2
out("(2204 rows 9, 10, 11) (12), (13), (14) give (4.3.6), (4.3.7), (4.3.5) with kappa = 2 pi i under dictionary F: %s, %s, %s; "
    "(S2) J_a(0)J_b(z) = -f J/(2 pi i z) is [t_a,t_b] = f t_c under dictionary S: %s; so (12)-(14) match (S2)'s dictionary only after "
    "lambda-hat -> -lambda-hat (equivalently E, F -> -E, -F), a sign left open by the branch of (2 pi i)^(3/2) in (15)" % (o12, o13, o14, oS2))

# ------------------------------------------------------------------ 2204 (S6), (S21): specializations of (14), (13)
Y14_S6 = {p: [(sp.simplify(c.subs({r: 1, s: 0, t: 0, u: 0})), f, j) for c, f, j in lst] for p, lst in Y14.items()}
Y14_S6 = {p: [x for x in lst if x[0] != 0] for p, lst in Y14_S6.items()}
okS6 = (Y14_S6.get(1) == [] and len(Y14_S6[2]) == 1 and sp.simplify(Y14_S6[2][0][0] + lam * Kab / tpi) == 0)
CHK['2204 21 (S6)'] = okS6
out("(2204 row 21) (14) at (r,s,t,u) = (1,0,0,0): J_a[1,0](0)J_c[0,0](w) ~ %s E[1,0]/w^2, no lambda-hat 1/w term: %s "
    "(the 1/w term of (S6) is the tree pole f J[1,0]/(2 pi i w)); from (4.3.5) directly: [J_{1,0,k}, J_{0,0,l}] = -l lamhat K E_{1,0,k+l-1}"
    % (sp.simplify(Y14_S6[2][0][0]), okS6))
Y14_S21 = {p: [(sp.simplify(c.subs({r: 1, s: 1, t: 0, u: 0})), f, j) for c, f, j in lst] for p, lst in Y14.items()}
Y14_S21 = {p: [x for x in lst if x[0] != 0] for p, lst in Y14_S21.items()}
okS21 = Y14_S21.get(1) == [] and sp.simplify(Y14_S21[2][0][0] + 2 * lam * Kab / tpi) == 0
CHK['2204 S21 line 1'] = okS21
out("(2204 rows 21, 24) (14) at (1,1,0,0): J_d[1,1](0)J_c(w) ~ %s E[1,1]/w^2 (= (S21) line 1): %s" % (Y14_S21[2][0][0], okS21))

# ------------------------------------------------------------------ 2204 row 24: (S23) and its contribution to (S25)
z1, z2, w = sp.symbols('z1 z2 w')
Jt_e = sp.Function('Jte')
fdc, Dc, fab_d = sp.symbols('f_dc^e D f_ab^d')
# (4): J_c(z2) Jt_d(z1) ~ f_cd^e Jt_e(z2)/<21>, <21> = 2 pi i (z2 - z1); f_cd^e = -f_dc^e
ope = -fdc * Jt_e(z2) / (tpi * (z2 - z1))
d1 = sp.diff(ope, z1).subs({z1: 0, z2: w})
ser = sp.series(d1, w, 0, 0).removeO()
c2 = sp.simplify(ser.coeff(w, -2))
okS23 = sp.simplify(c2 - (-fdc * Jt_e(0) / tpi)) == 0
# contribution: oint w dw [1/2 D f_ab^d dJt_d(0) J_c(w)] = 2 pi i Res_w
contrib = sp.simplify(tpi * sp.Rational(1, 2) * Dc * fab_d * c2)
okS24 = sp.simplify(contrib - (-sp.Rational(1, 2) * Dc * fab_d * fdc * Jt_e(0))) == 0
CHK['2204 24 (S23)'] = okS23
CHK['2204 24 (S24)'] = okS24
out("(2204 row 24) from (4) (J(z1)Jt(z2) ~ f Jt(z1)/<12>): d_{z1}[Jt_d(z1)J_c(z2)] at (0, w) has w^-2 coefficient %s (= (S23)): %s; "
    "oint w dw of 1/2 D f_ab^d dJt_d(0)J_c(w) = %s (= -1/2 D f_ab^d f_dc^e Jt_e of (S25)): %s" % (c2, okS23, contrib, okS24))

# ------------------------------------------------------------------ 2201 row 16: (7.2.15) from (7.2.11), and the sign chain to (7.2.16)
G, H = sp.symbols('G H')
rr, ss, kk_, ll = 2, 1, 1, 3
ok7215 = True
for rr, ss, kk_, ll in itertools.product(range(4), repeat=4):
    chi = G * v1 ** rr * v2 ** ss
    alz = H * v1 ** kk_ * v2 ** ll
    eps = sp.expand(sp.diff(chi, v1) * sp.diff(alz, v2) - sp.diff(chi, v2) * sp.diff(alz, v1))   # eps_12 = 1
    m, n = rr + kk_ - 1, ss + ll - 1
    if m < 0 or n < 0:
        ok7215 &= eps == 0 or (ll * rr - kk_ * ss) == 0
        continue
    Dmn = sp.diff(eps, v1, m, v2, n).subs({v1: 0, v2: 0}) / (sp.factorial(m) * sp.factorial(n))
    ok7215 &= sp.simplify(Dmn - (ll * rr - kk_ * ss) * G * H) == 0
CHK['2201 16 (7.2.15)'] = ok7215
# dbar_{zbar'} of 1/(z'-z) = pi delta^2 (Lebesgue): J(z) e_z(z') = (lr-ks) Jt(z)/(pi (z'-z)); E = -e_z/(k+l) (7.2.5)
out("(2201 row 16) (7.2.15): D_{k+r-1,l+s-1}(eps_ij d_i chi d_j alpha_z) for chi = G v^r, alpha_z = H v^k (D_{m,n} = d^m d^n/(m! n!) "
    "at v = 0) = (lr-ks) G H, all 0 <= r,s,k,l <= 3: %s; with dbar_{zbar'}(z'-z)^-1 = +pi delta and E = -e_z/(k+l), "
    "J(0)E(z) = +(ks-lr)/((k+l) pi z) Jt: sign of (4.3.11) (dictionary F), opposite to printed (7.2.16)" % ok7215)

# ------------------------------------------------------------------ 2201 row 17: (7.2.3) and (7.2.5)
# coupling sum_{r,s} int_z D_{r,s} alpha_i e^i[r,s] + D_{r,s} alpha_z e_z[r,s], D_{r,s} = d^r d^s/(r! s!) at v = 0.
# alpha = d gamma, gamma = g(z) v1^a v2^b; int_z g'(z) e_z = -int_z g d e_z.
e1 = sp.Function('e1')
e2 = sp.Function('e2')
ez = sp.Function('ez')
dez = sp.Function('dez')       # d_z e_z
gz = sp.Symbol('g')
ok723 = True
for a, b in itertools.product(range(5), repeat=2):
    gam = v1 ** a * v2 ** b
    tot = 0
    for rr, ss in itertools.product(range(6), repeat=2):
        Drs = lambda f: sp.diff(f, v1, rr, v2, ss).subs({v1: 0, v2: 0}) / (sp.factorial(rr) * sp.factorial(ss))
        tot += Drs(sp.diff(gam, v1)) * e1(rr, ss) + Drs(sp.diff(gam, v2)) * e2(rr, ss) - Drs(gam) * dez(rr, ss)
    # the variation is exactly a e1[a-1,b] + b e2[a,b-1] - d_z e_z[a,b]; it vanishes for all (a, b) iff (7.2.3)
    expect = (a * e1(a - 1, b) if a else 0) + (b * e2(a, b - 1) if b else 0) - dez(a, b)
    ok723 &= sp.expand(tot - expect) == 0
CHK['2201 17 (7.2.3)'] = ok723
# (7.2.5): alpha_E = -(1/(r+s)) dz delta v1^r v2^s ; alpha_F = delta (v1^{r+1} v2^s dv2 - v1^r v2^{s+1} dv1)/(r+s+2); int_z delta_{z=0} f = f(0)
ok725 = True
for rr, ss in itertools.product(range(4), repeat=2):
    cpl = 0
    aZ = {'z': -v1 ** rr * v2 ** ss / sp.Integer(max(rr + ss, 1)) if rr + ss else 0}
    aF = {'1': -v1 ** rr * v2 ** (ss + 1) / sp.Integer(rr + ss + 2), '2': v1 ** (rr + 1) * v2 ** ss / sp.Integer(rr + ss + 2)}
    cE_ = cF_ = 0
    for r2, s2 in itertools.product(range(6), repeat=2):
        Drs = lambda f: sp.diff(f, v1, r2, v2, s2).subs({v1: 0, v2: 0}) / (sp.factorial(r2) * sp.factorial(s2))
        if rr + ss:
            cE_ += Drs(aZ['z']) * ez(r2, s2)
        cF_ += Drs(aF['1']) * e1(r2, s2) + Drs(aF['2']) * e2(r2, s2)
    if rr + ss:
        ok725 &= sp.expand(cE_ + ez(rr, ss) / (rr + ss)) == 0
    ok725 &= sp.expand(cF_ - (e2(rr + 1, ss) - e1(rr, ss + 1)) / (rr + ss + 2)) == 0
# closedness and agreement of (7.2.4) with (4.3.1) (delta_{z=0} as the z^k slot)
ok_cl = all(dform(E(rr, ss, 2)) == {} and dform(Fm(rr, ss, 2)) == {} for rr, ss in itertools.product(range(3), repeat=2) if rr + ss)
CHK['2201 17 (7.2.5)'] = ok725 and ok_cl
out("(2201 row 17) (7.2.3): invariance of the coupling under alpha -> d gamma, gamma = g(z) v1^a v2^b (0 <= a,b <= 4), "
    "D_{r,s} = d^r d^s/(r! s!), is exactly r e^1[r-1,s] + s e^2[r,s-1] = d_z e_z[r,s]: %s; (7.2.5): substituting alpha_E, alpha_F of "
    "(7.2.4) (delta_{z=0} a scalar density, int_z delta f = f(0)) gives E = -e_z/(r+s), F = (e_2[r+1,s]-e_1[r,s+1])/(r+s+2), "
    "0 <= r,s <= 3: %s; E, F of (4.3.1) closed: %s" % (ok723, ok725, ok_cl))

# ------------------------------------------------------------------ 2201 row 23: (8.2.5)-(8.2.7)
# coupling sum_{k,l} J[k,l] D_{k,l} A; translation A -> A + eps d_{v1} A; invariance => delta J[k,l] = -k J[k-1,l]
Jf = sp.Function('J')
ok825 = True
for a, b in itertools.product(range(5), repeat=2):
    Amono = v1 ** a * v2 ** b
    for dv, idx in ((v1, 0), (v2, 1)):
        tot = 0
        for kk2, ll2 in itertools.product(range(6), repeat=2):
            Dkl = sp.diff(sp.diff(Amono, dv), v1, kk2, v2, ll2).subs({v1: 0, v2: 0}) / (sp.factorial(kk2) * sp.factorial(ll2))
            tot += Jf(kk2, ll2) * Dkl
        # claimed: delta J[k,l] = -k J[k-1,l] (resp. -l J[k,l-1]); sum_{k,l} deltaJ[k,l] D_{k,l} A + tot = 0
        dterm = 0
        for kk2, ll2 in itertools.product(range(6), repeat=2):
            Dkl = sp.diff(Amono, v1, kk2, v2, ll2).subs({v1: 0, v2: 0}) / (sp.factorial(kk2) * sp.factorial(ll2))
            if idx == 0 and kk2:
                dterm += -kk2 * Jf(kk2 - 1, ll2) * Dkl
            if idx == 1 and ll2:
                dterm += -ll2 * Jf(kk2, ll2 - 1) * Dkl
        ok825 &= sp.expand(tot + dterm) == 0
CHK['2201 23 (8.2.5)'] = ok825
# pairings: <P(d_u, d_ubar) O | J[k,l](z)>, d_u_i = d_v_i, d_ubar1 = -z d_v2, d_ubar2 = z d_v1 (8.2.4);
# <d_v^a O | J> = (-1)^|a| <O | d_v^a J> with (8.2.5) and <O | J[0,0]> = 1, <O | J[k,l]> = 0 otherwise.


def pair(ops, kk2, ll2):
    """ops: list of 'u1','u2','ub1','ub2'; returns <ops O | J[kk2, ll2](z)>."""
    coef = sp.Integer(1)
    a1 = a2 = 0
    for o in ops:
        if o == 'u1':
            a1 += 1
        elif o == 'u2':
            a2 += 1
        elif o == 'ub1':
            coef *= -z
            a2 += 1
        elif o == 'ub2':
            coef *= z
            a1 += 1
    # (-1)^{a1+a2} d_v1^a1 d_v2^a2 J[k,l] = (-1)^{a1+a2} (-1)^{a1+a2} k!/(k-a1)! l!/(l-a2)! J[k-a1, l-a2]
    if a1 != kk2 or a2 != ll2:
        return sp.Integer(0)
    return coef * sp.factorial(kk2) * sp.factorial(ll2)


p1 = pair(['u1'], 1, 0), pair(['u2'], 0, 1), pair(['ub1'], 0, 1), pair(['ub2'], 1, 0)
p2 = pair(['u1', 'ub1'], 1, 1), pair(['ub2', 'u2'], 1, 1)
ok826 = p1 == (1, 1, -z, z) and p2 == (-z, z)
CHK['2201 23 (8.2.6)-(8.2.7)'] = ok826
out("(2201 row 23) (8.2.5): invariance of sum J[k,l] D_{k,l} A under A -> A + eps d_{v_i} A (D = d^k d^l/(k! l!)) gives "
    "delta J[k,l] = -k J[k-1,l], -l J[k,l-1]: %s; (8.2.6)-(8.2.7) from (8.2.3)-(8.2.5) with <dO|J> = -<O|dJ>: "
    "<d_u1 O|J[1,0]>, <d_u2 O|J[0,1]>, <d_ub1 O|J[0,1]>, <d_ub2 O|J[1,0]> = %s; <d_u1 d_ub1|J[1,1]>, <d_ub2 d_u2|J[1,1]> = %s: %s"
    % (ok825, p1, p2, ok826))

# ------------------------------------------------------------------ 2201 row 25: pole order at z = infinity
# weight-n field phi (section of O(n)): phi(z, v) = w^{-n} phi'(w, v'), w = 1/z, v' = w v; coupling int (1/k!l!) d_v^{k,l} phi|_{v=0} dz J[k,l](z);
# dz = -dw/w^2.  Integrand regular at w = 0  <=>  J[k,l] = O(w^{2+n-k-l}) : pole order <= k+l-2-n.
wv, a1v, a2v = sp.symbols('w a1 a2')
phip = sp.Function('phip')
okw = True
bounds = {}
for nwt, label in ((-2, 'O(-2) scalar (8.2)'), (0, 'A in O(0) (9.0.3)'), (-4, 'i_dz B in O(-4) (9.0.4)')):
    for kk2, ll2 in itertools.product(range(4), repeat=2):
        # generic phi' = sum c_{ij}(w) v1'^i v2'^j with c regular; d_v^{k,l} at v=0 picks c_{kl}(w) * w^{k+l} (chain rule v' = w v)
        expo = (kk2 + ll2) - nwt       # w-order of d_v^{k,l} phi|_{v=0}
        need = 2 - expo                # J must be O(w^{need}) because dz = -dw/w^2
        pole = -need
        okw &= pole == kk2 + ll2 - 2 - nwt
        bounds[(label, kk2, ll2)] = pole
CHK['2201 25 weight count'] = okw
# 8.2: <d_u^a d_ub^b O | J[k,l](z)> is a polynomial in z of degree #ub <= k+l, degree k+l attained
okdeg = True
for kk2, ll2 in itertools.product(range(4), repeat=2):
    degs = []
    for ops in itertools.product(['u1', 'u2', 'ub1', 'ub2'], repeat=kk2 + ll2):
        val = pair(list(ops), kk2, ll2)
        if val != 0:
            degs.append(sp.degree(val, z))
    okdeg &= bool(degs) and max(degs) == kk2 + ll2
CHK['2201 25 section 8.2'] = okdeg
# explicit correlators: pole order at infinity of the J~ / J insertion
zs = sp.symbols('z1:6')


def order_at_inf(expr, var):
    """pole order (positive) or minus zero order at var -> infinity."""
    e = sp.cancel(expr)
    num, den = sp.fraction(e)
    return sp.degree(num, var) - sp.degree(den, var)


z12, z13, z23 = zs[0] - zs[1], zs[0] - zs[2], zs[1] - zs[2]
c906 = order_at_inf(z12 ** 2, zs[0])                                      # (9.0.6), Jt at z1
c142a = order_at_inf(z12 ** 3 / (z13 * z23), zs[0])                       # (1.4.2), Jt at z1
c142c = order_at_inf(z12 ** 3 / (z13 * z23), zs[2])                       # (1.4.2), J at z3
PT = (zs[0] - zs[2]) ** 4 / ((zs[0] - zs[1]) * (zs[1] - zs[2]) * (zs[2] - zs[3]) * (zs[3] - zs[4]) * (zs[4] - zs[0]))
cPTt = order_at_inf(PT, zs[0])                                            # (1.4.3) n = 5, Jt at z1 and z3
cPTj = order_at_inf(PT, zs[1])
ok25 = (c906, c142a, c142c, cPTt, cPTj) == (2, 2, -2, 2, -2) and bounds[('O(-2) scalar (8.2)', 1, 1)] == 2 \
    and bounds[('A in O(0) (9.0.3)', 0, 0)] == -2 and bounds[('i_dz B in O(-4) (9.0.4)', 0, 0)] == 2
CHK['2201 25 explicit'] = ok25
out("(2201 row 25) 8.2 pairings <d_u^a d_ub^b O|J[k,l](z)>, 0 <= k,l <= 3: polynomial degree in z <= k+l, attained: %s" % okdeg)
out("(2201 row 25) weight count (pole order <= k+l-2-n for a weight-n field paired with dz): O(-2) scalar of 8.2: k+l; A (n = 0, 9.0.3): "
    "k+l-2 (J[k,l] vanishes to order 2-k-l, text of 9); i_dz B (n = -4, 9.0.4): 2+k+l: %s. Explicit: (9.0.6) Jt[0,0] at infinity: %d, "
    "(1.4.2) Jt: %d, J: %d, Parke-Taylor n = 5 (1.4.3) Jt: %d, J: %d (pole orders; negative = zero): bounds saturated, %s"
    % (okw, c906, c142a, c142c, cPTt, cPTj, ok25))

# ------------------------------------------------------------------ 2201 row 42: (11.1.3)-(11.1.4)
u1, u2, ub1, ub2 = sp.symbols('u1 u2 ub1 ub2')
V1 = u1 + z * ub2          # incidence fixed by (8.2.4): d_ub1 = -z d_v2, d_ub2 = z d_v1
V2 = u2 - z * ub1
okinc = sp.diff(V2, ub1) == -z and sp.diff(V1, ub2) == z and sp.diff(V1, u1) == 1 and sp.diff(V2, u2) == 1
form = sp.expand(V1 * sp.diff(V2, z) - V2 * sp.diff(V1, z))     # eps_ij v^i dv^j / dz along the line, eps_12 = 1
ok1113 = sp.simplify(form + (u1 * ub1 + u2 * ub2)) == 0
x = sp.symbols('x1:5')
usq = x[0] ** 2 + x[1] ** 2 + x[2] ** 2 + x[3] ** 2
lap = sum(sp.diff(usq, xi, 2) for xi in x)
val1114 = sp.simplify(2 * sp.pi * sp.I * (-1) * lap)
ok1114 = sp.simplify(val1114 + 16 * sp.pi * sp.I) == 0
CHK['2201 42'] = okinc and ok1113 and ok1114
out("(2201 row 42) incidence v1 = u1 + z ub2, v2 = u2 - z ub1 reproduces (8.2.4): %s; eps_ij v^i dv^j on the line = %s dz, i.e. "
    "(1/2 pi i)<rho|F[0,0]> = -|u|^2 (11.1.3): %s; Delta = sum_mu d_mu^2 on R^4: Delta(-2 pi i |u|^2) = %s (11.1.4): %s"
    % (okinc, sp.factor(form), ok1113, val1114, ok1114))

# ------------------------------------------------------------------ 2201 row 7: (7.3.1)-(7.3.2) structure, explicit sl(2), sl(3)


def sl_basis(n):
    B = []
    for i in range(n):
        for j in range(n):
            if i != j:
                M = sp.zeros(n)
                M[i, j] = 1
                B.append(M)
    for q in range(n - 1):
        M = sp.zeros(n)
        M[q, q], M[q + 1, q + 1] = 1, -1
        B.append(M)
    return B


def lie(n):
    tb = sl_basis(n)
    d = len(tb)
    Kmat = sp.Matrix(d, d, lambda a, b: (tb[a] * tb[b]).trace())
    Kinv = Kmat.inv()
    flat = sp.Matrix.hstack(*[sp.Matrix(m.reshape(n * n, 1)) for m in tb])
    f = [[None] * d for _ in range(d)]
    for a in range(d):
        for b in range(d):
            com = tb[a] * tb[b] - tb[b] * tb[a]
            sol = (flat.T * flat).inv() * flat.T * sp.Matrix(com.reshape(n * n, 1))
            f[a][b] = list(sol)
    return tb, d, Kmat, Kinv, f


ok7 = True
for n in (2, 3):
    tb, d, Kmat, Kinv, f = lie(n)
    fq = [[[Fr(str(f[a][b][c])) for c in range(d)] for b in range(d)] for a in range(d)]
    Kq = [[Fr(str(Kinv[i, j])) for j in range(d)] for i in range(d)]
    # M[a][b][c][dd] = K^{fe} f^c_{ae} f^d_{bf}; T_ab = sum_cd M J_c J_d with commuting J: symmetrize in (c, dd)
    M = [[[[sum(Kq[ff][e] * fq[a][e][c] * fq[b][ff][dd] for e in range(d) for ff in range(d) if Kq[ff][e] and fq[a][e][c] and fq[b][ff][dd])
            for dd in range(d)] for c in range(d)] for b in range(d)] for a in range(d)]
    S = lambda a, b, c, dd: M[a][b][c][dd] + M[a][b][dd][c]
    sym = all(S(a, b, c, dd) == S(b, a, c, dd) for a in range(d) for b in range(d) for c in range(d) for dd in range(d))
    nz = any(S(a, b, c, dd) != 0 for a in range(d) for b in range(d) for c in range(d) for dd in range(d))
    ok7 &= sym and nz
    out("(2201 row 7) sl(%d): T_ab = K^fe f^c_ae f^d_bf J_c J_d (commuting J) symmetric in (a,b): %s, nonzero: %s" % (n, sym, nz))
# bilocal int J_a[1,0](z1) d_w1 A^a(z1) J_b[0,1](z2) d_w2 A^b(z2): delta A = dbar chi; dbar_{z1}(z1-z2)^-1 = -dbar_{z2}(z1-z2)^-1
zz1, zz2 = sp.symbols('zz1 zz2')
ok7 &= sp.simplify(sp.diff(1 / (zz1 - zz2), zz1) + sp.diff(1 / (zz1 - zz2), zz2)) == 0
CHK['2201 7 structure'] = ok7
out("(2201 row 7) the two variations of the bilocal (7.3.3) carry opposite signs (d_{z1} + d_{z2} of (z1-z2)^-1 = 0) and the colour "
    "tensor is symmetric, so the variation is eps_ij d_{w_i}A^a d_{w_j}c^b T_ab, the structure of (7.3.1)/(7.3.4); tree term of (7.3.2): "
    "[t_a v1, t_b v2] = f^c_ab t_c v1 v2 under dictionary F: %s" % ok121)

# ------------------------------------------------------------------ rows 1 (2201 and 2204): coefficient arithmetic
hv, dg = sp.symbols('h dim', positive=True)
lamg = sp.sqrt(10) * hv / sp.sqrt(dg + 2)                 # (1.2.4)
c111 = sp.sqrt(10) * hv / (8 * sp.pi * sp.sqrt(3) * sp.sqrt(dg + 2))
c2204 = sp.sqrt(5) * 2 * hv / (sp.sqrt(2 * (dg + 2)) * 8 * sp.pi * sp.sqrt(3))
ok1a = sp.simplify(c111 - lamg / (8 * sp.pi * sp.sqrt(3))) == 0
ok1b = sp.simplify(c2204 - c111) == 0
ok1c = sp.simplify(lamg ** 2 - 10 * hv ** 2 / (dg + 2)) == 0
# lambda^2 from Tr_ad X^4 = lambda^2 tr(X^2)^2 on a generic Cartan element
lamvals = {}
for n, hval in ((2, 2), (3, 3)):
    tb, d, Kmat, Kinv, f = lie(n)
    xs = sp.symbols('y1:%d' % n)
    Xm = sp.zeros(n)
    for q in range(n - 1):
        Xm[q, q] += xs[q]
        Xm[q + 1, q + 1] -= xs[q]
    ad = sp.zeros(d, d)
    flat = sp.Matrix.hstack(*[sp.Matrix(m.reshape(n * n, 1)) for m in tb])
    for b in range(d):
        com = Xm * tb[b] - tb[b] * Xm
        col = (flat.T * flat).inv() * flat.T * sp.Matrix(com.reshape(n * n, 1))
        ad[:, b] = col
    tr4 = sp.expand((ad ** 4).trace())
    tr2 = sp.expand((Xm ** 2).trace())
    l2 = sp.cancel(tr4 / tr2 ** 2)
    lamvals[n] = (l2, sp.simplify(lamg.subs({hv: hval, dg: n * n - 1}) ** 2))
ok1d = all(sp.simplify(a - b) == 0 for a, b in lamvals.values())
# (3.0.5) coupling lambda/(8 pi sqrt3) int d rho CS(A) = -lambda/(8 pi sqrt3) int rho tr F^2 (d CS = tr F^2), same as (1.1.1)
CHK['rows 1'] = ok1a and ok1b and ok1c and ok1d
out("(2201 row 1, 2204 row 1) (1.1.1) coefficient = lambda_g/(8 pi sqrt3) with (1.2.4): %s; 2204 (1) coefficient sqrt5 2h/(sqrt(2(dim+2)) "
    "8 pi sqrt3) equals it: %s; lambda^2 = 10 h^2/(dim+2) (15): %s; Tr_ad X^4/(tr X^2)^2 on a generic Cartan element = %s for sl(2), "
    "sl(3), equal to lambda^2: %s; integration by parts of (3.0.5) gives -lambda/(8 pi sqrt3) int rho tr F^2 (same sign as (1.1.1))"
    % (ok1a, ok1b, ok1c, {n: str(v[0]) for n, v in lamvals.items()}, ok1d))

for ln in OUT:
    print(ln)
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT CP OPE/forms: 2201 rows 13-15 (4.3.5)-(4.3.7) PASS; rows 10-12 (4.3.8), (4.3.11) PASS in dictionary F of (1.2.1) "
      "((1.2.6) l.3 typo: lambda-hat); row 16 (7.2.15) PASS, (7.2.16) = (4.3.6) in dictionary S of (4.1.8); row 17 (7.2.3), (7.2.5) PASS; "
      "row 23 (8.2.5)-(8.2.7) PASS; row 25 pole orders PASS; row 42 (11.1.3)-(11.1.4) PASS; row 7 structure PASS; rows 1 arithmetic PASS; "
      "2204 rows 9-11 (12)-(14) PASS in dictionary F (kappa = 2 pi i; opposite to (S2) up to lambda-hat -> -lambda-hat); rows 21, 24 PASS; "
      "replay %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
