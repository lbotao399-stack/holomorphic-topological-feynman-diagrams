#!/usr/bin/env python3
"""Costello-Paquette 2204.05301: one-loop OPE expansions, the no-axion associativity failure, (17)-(18), (S54), (S57)-(S59).

Rows 5, 7, 13, 14, 33, 34 of arXiv:2204.05301.
Conventions of 2204: <ij> = 2 pi i z_ij, [ij] = -2 eps_{ab} lt_i^a lt_j^b with eps_{12} = +1, J[1] = lt^1 J[1,0] + lt^2 J[0,1],
(4) J_a(z1)J_b(z2) ~ f_ab^c J_c(z1)/<12>, [t_a,t_b] = f_ab^c t_c, K_ab = tr(t_a t_b) (fundamental), Tr = adjoint trace.
Colour checks use exact sl(2), sl(3) structure constants (Fractions).
"""
import itertools
import sys
sys.dont_write_bytecode = True
from fractions import Fraction as Fr
import sympy as sp

CHK = {}
OUT = []


def out(s):
    OUT.append(s)


tpi = 2 * sp.pi * sp.I


# ------------------------------------------------------------------ exact sl(n) data
def sl_basis(n):
    B = []
    for i in range(n):
        for j in range(n):
            if i != j:
                M = [[Fr(0)] * n for _ in range(n)]
                M[i][j] = Fr(1)
                B.append(M)
    for q in range(n - 1):
        M = [[Fr(0)] * n for _ in range(n)]
        M[q][q], M[q + 1][q + 1] = Fr(1), Fr(-1)
        B.append(M)
    return B


def mm(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def lie(n):
    tb = sl_basis(n)
    d = len(tb)
    Kmat = sp.Matrix(d, d, lambda a, b: sp.Rational(str(tr(mm(tb[a], tb[b])))))
    Kinv = [[Fr(str(x)) for x in Kinv_row] for Kinv_row in Kmat.inv().tolist()]
    K = [[Fr(str(x)) for x in row] for row in Kmat.tolist()]
    # f[a][b][c]: [t_a, t_b] = f_ab^c t_c, via c-component = sum_d K^{cd} tr([t_a,t_b] t_d)
    f = [[[Fr(0)] * d for _ in range(d)] for _ in range(d)]
    for a in range(d):
        for b in range(d):
            AB, BA = mm(tb[a], tb[b]), mm(tb[b], tb[a])
            com = [[AB[i][j] - BA[i][j] for j in range(n)] for i in range(n)]
            prj = [tr(mm(com, tb[e])) for e in range(d)]
            for c in range(d):
                f[a][b][c] = sum(Kinv[c][e] * prj[e] for e in range(d))
    # adjoint matrices (ad t_a)_{c b} = f_ab^c
    ad = [[[f[a][b][c] for b in range(d)] for c in range(d)] for a in range(d)]
    return tb, d, K, Kinv, f, ad


LIE = {n: lie(n) for n in (2, 3)}
HV = {2: 2, 3: 3}

# ------------------------------------------------------------------ row 5: (6) -> (7) -> (8)
z1, z2, Nc, eps = sp.symbols('z1 z2 N_c epsilon')
Jt = sp.Function('Jt')
br12 = sp.Symbol('sq12')                       # [12]
a12 = tpi * (z1 - z2)
e6 = -Nc / (96 * sp.pi ** 2) * br12 / a12 ** 2 * Jt((z1 + z2) / 2)
e7 = -Nc / (96 * sp.pi ** 2) * br12 / a12 ** 2 * Jt(z1) + Nc / (192 * sp.pi ** 2) * br12 / a12 * sp.Derivative(Jt(z1), z1) / tpi
diff67 = sp.series((e6 - e7).subs(z2, z1 + eps).doit(), eps, 0, 1).removeO()
sing = [sp.simplify(diff67.coeff(eps, p)) for p in (-2, -1)]
ok67 = all(x == 0 for x in sing)
# (8): coefficient of lt1^1 lt2^2 in [12] = -2(lt1^1 lt2^2 - lt1^2 lt2^1) is -2
l11, l12, l21, l22 = sp.symbols('l11 l12 l21 l22')
sq = -2 * (l11 * l22 - l12 * l21)
c8 = sp.Poly(sq, l11, l12, l21, l22).coeff_monomial(l11 * l22)
e8_dbl = sp.simplify(-Nc / (96 * sp.pi ** 2) * c8)
e8_sim = sp.simplify(Nc / (192 * sp.pi ** 2) * c8)
ok8 = sp.simplify(e8_dbl - Nc / (48 * sp.pi ** 2)) == 0 and sp.simplify(e8_sim + Nc / (96 * sp.pi ** 2)) == 0
CHK['5 (6)-(7)'] = ok67
CHK['5 (7)-(8)'] = ok8
out("(2204 row 5) (6) - (7) expanded at z2 = z1 + eps: eps^-2, eps^-1 coefficients %s (J~((z1+z2)/2) = J~(z1) - <12>/(2 2 pi i) dJ~): %s; "
    "coefficient of lt1^1 lt2^2 in [12] is %s, so (7) gives (8): N/(48 pi^2) f J~/<12>^2 - N/(96 pi^2) f dJ~/(2 pi i <12>): %s"
    % (sing, ok67, c8, ok8))

# ------------------------------------------------------------------ row 7: (9)-(11) without the axion
w, z = sp.symbols('w z')
# inner: oint_w (w+z) J_b[0,1](z) J_c(w+z) dw with the tree OPE J_b(z1)J_c(z2) ~ f_bc^d J_d(z1)/(2 pi i (z1-z2))
inner = 2 * sp.pi * sp.I * sp.residue((w + z) / (tpi * (z - (w + z))), w, 0)      # times f_bc^d J_d[0,1](z)
ok10 = sp.simplify(inner + z) == 0
# outer: oint_z J_a[1,0](0) (-z) f_bc^d J_d[0,1](z) dz with (8) at z1 = 0, z2 = z, <12> = -2 pi i z
A12 = tpi * (0 - z)
dbl = Nc / (48 * sp.pi ** 2) / A12 ** 2                  # times f_ad^e J~_e(0)
sim = -Nc / (96 * sp.pi ** 2) / A12 / tpi                 # times f_ad^e dJ~_e(0)
outer_J = sp.simplify(2 * sp.pi * sp.I * sp.residue(-z * dbl, z, 0))
outer_dJ = sp.simplify(2 * sp.pi * sp.I * sp.residue(-z * sim, z, 0))
ok11 = sp.simplify(outer_J - (-Nc / (48 * sp.pi ** 2) / tpi)) == 0 and outer_dJ == 0
# first RHS term: tree J_a[1,0](0)J_c(w) has only a simple pole: oint w * (1/w) dw = 0
rhs1 = sp.simplify(2 * sp.pi * sp.I * sp.residue(w * (1 / w), w, 0))
lines7 = []
ok7c = True
for n in (2, 3):
    tb, d, K, Kinv, f, ad = LIE[n]
    # LHS: 1/z coefficient of K^ab J_a[1,0](0) J_b[0,1](z): tree f_ab^c J_c[1,1] and (8) f_ab^c J~ terms, all through K^ab f_ab^c
    lhs0 = all(sum(Kinv[a][b] * f[a][b][c] for a in range(d) for b in range(d)) == 0 for c in range(d))
    # K^ab f_ad^e f_bc^d = 2 h delta^e_c
    X = [[sum(Kinv[a][b] * f[a][dd][e] * f[b][c][dd] for a in range(d) for b in range(d) for dd in range(d)) for c in range(d)] for e in range(d)]
    cas = all(X[e][c] == (2 * HV[n] if e == c else 0) for e in range(d) for c in range(d))
    ok7c &= lhs0 and cas
    lines7.append("sl(%d): K^ab f_ab^c = 0 (LHS of (9) = 0): %s; K^ab f_ad^e f_bc^d = 2h delta^e_c = %d delta: %s" % (n, lhs0, 2 * HV[n], cas))
CHK['7'] = ok10 and ok11 and rhs1 == 0 and ok7c
out("(2204 row 7) (9) without axion: inner w-contour gives -z f_bc^d J_d[0,1](z) (10): %s; outer z-contour with (8) gives %s f_ad^e f_bc^d J~_e "
    "(dJ~ term %s) = -(1/2 pi i)(N/48 pi^2) (11): %s; first RHS term (simple pole times w) = %s; %s"
    % (ok10, outer_J, outer_dJ, ok11, rhs1, "; ".join(lines7)))

# ------------------------------------------------------------------ row 13: (17) against (8), (21) and 2201 (1.2.2)
hv = sp.Symbol('h')
Dv = -hv / (tpi ** 3 * 12)
Cv = sp.Rational(3, 2) / (tpi ** 3 * 12)
d17_dbl = Dv / (tpi * z ** 2)
d17_sim = Dv / 2 / (tpi * z)
ok17D = sp.simplify((dbl - d17_dbl).subs(Nc, hv)) == 0 and sp.simplify((sim - d17_sim).subs(Nc, hv)) == 0
# midpoint: D f J~(z/2)/(2 pi i z^2) has the same singular part
mid = sp.series(Dv * Jt(z / 2) / (tpi * z ** 2), z, 0, 0).removeO()
okmid = sp.simplify((mid - (d17_dbl * Jt(0) + d17_sim * sp.Subs(sp.Derivative(Jt(z), z), z, 0))).doit()) == 0
# tree conversion 2201 -> 2204: (1.2.1) J^a(0)J^b(z) ~ +f J/z  vs  (S2) -f J/(2 pi i z): factor rho = -1/(2 pi i)
rho = sp.Rational(-1) / tpi
# C-term: rho * 2201 (1.2.2) l.1 = (17) C-term, colour tensors explicit (commuting symbols)
ok_line1 = True
for n in (2,):
    tb, d, K, Kinv, f, ad = LIE[n]
    Js = sp.symbols('J0:%d' % d)
    Ts = sp.symbols('T0:%d' % d)
    for a in range(d):
        for b in range(d):
            l1 = sum(Kinv[ff][e] * f[a][e][c] * f[b][ff][dd] * (Ts[c] * Js[dd] + Js[c] * Ts[dd])
                     for e in range(d) for ff in range(d) for c in range(d) for dd in range(d) if f[a][e][c] and f[b][ff][dd])
            r17 = sum(Kinv[ff][e] * (f[a][e][c] * f[b][ff][dd] + f[a][e][dd] * f[b][ff][c]) * Js[c] * Ts[dd]
                      for e in range(d) for ff in range(d) for c in range(d) for dd in range(d))
            ok_line1 &= sp.expand(sp.nsimplify(l1) - sp.nsimplify(r17)) == 0
CHK['13 D terms = (8)'] = ok17D
CHK['13 midpoint'] = okmid
CHK['13 C term = rho (1.2.2) l.1'] = ok_line1
out("(2204 row 13) (17) D-terms D/(2 pi i z^2) f J~ + (1/2)D/(2 pi i z) f dJ~ with D = -h/((2 pi i)^3 12) equal (8) at z1 = 0, z2 = z, h = N_c: "
    "%s; they are the singular part of D f J~(z/2)/(2 pi i z^2) (midpoint form of (6)): %s; tree normalizations give rho = (S2)/(1.2.1) = %s, "
    "and rho x 2201 (1.2.2) line 1 = (17) C-term -C/(2 pi i z) K^fe (f^c_ae f^d_bf + f^d_ae f^c_bf) J_c J~_d for sl(2), all a, b: %s"
    % (ok17D, okmid, rho, ok_line1))

# ------------------------------------------------------------------ row 14: (18)
C = sp.Symbol('C')
pred18 = rho * C          # coefficient of (1/z) K f f J~ J~ in 2204 normalization (same factor as line 1)
printed18 = C
ratio = sp.simplify(printed18 / pred18)
# alternative reading C_2201 = -C_2204 with factor +1/(2 pi i): line 1 -> C_2201/(2 pi i z) = -C/(2 pi i z) (= (17)); line 2 -> same
pred18b = (-C) / tpi
CHK['14 (18) differs'] = sp.simplify(pred18 - pred18b) == 0 and ratio != 1
out("(2204 row 14) (18) line 1: the conversion that maps 2201 (1.2.2) line 1 to the C-term of (17) maps line 2 to %s K f f J~ J~/z "
    "(either conversion factor -1/(2 pi i) with C_2201 = C, or +1/(2 pi i) with C_2201 = -C); printed (18): C/z; printed/converted = %s "
    "(FAIL recorded: (18) lacks -1/(2 pi i))" % (sp.simplify(pred18), ratio))

# ------------------------------------------------------------------ row 33: (S54) from (18)
lt1 = sp.symbols('m1 m2')     # lt_1 components
lt2 = sp.symbols('n1 n2')     # lt_2 components
Cp, T, z12 = sp.symbols("C' T z12")
# J~_b[lt_1](z1) J_a[lt_2](z2) = J_a[lt_2](z2) J~_b[lt_1](z1); (18): J_a[1,0](0)J~_b[0,1](z) ~ C' T/z, J_a[0,1](0)J~_b[1,0](z) ~ -C' T/z, z = z1 - z2
s54 = (lt2[0] * lt1[1] * Cp * T - lt2[1] * lt1[0] * Cp * T) / z12
sq12 = -2 * (lt1[0] * lt2[1] - lt1[1] * lt2[0])
ang12 = tpi * z12
okS54 = sp.simplify(s54 - sp.pi * sp.I * Cp * sq12 / ang12 * T) == 0
CHK['33 (S54)'] = okS54
out("(2204 row 33) (18) in generating functions: J~[1](z1)J[1](z2) contains pi i C' [12]/<12> K^fe f^c_ae f^d_bf J~_c J~_d (C' the (18) "
    "coefficient: printed C, or -C/(2 pi i) from row 14), i.e. proportional to [12]/<12> :J~J~: as stated in (S54): %s" % okS54)

# ------------------------------------------------------------------ row 34: (S57)-(S59)
m1, m2, n1, n2 = sp.symbols('p1 p2 q1 q2')        # lt_2 = (p1, p2), lt_3 = (q1, q2)
a23 = sp.Symbol('a23')                           # <23>
X8 = Nc / (48 * sp.pi ** 2)                       # (8) double-pole coefficient
# J_a2[1](z2) J_a3[1](z3) double pole: lt2^1 lt3^2 X f_23^c + lt2^2 lt3^1 (J_a2[0,1](z2) J_a3[1,0](z3) = -X f_23^c/<23>^2)
s57 = (m1 * n2 - m2 * n1) * X8 / a23 ** 2
sq23 = -2 * (m1 * n2 - m2 * n1)
okS57 = sp.simplify(s57 - (-sq23 * Nc / (96 * sp.pi ** 2 * a23 ** 2))) == 0
# (S50) at n = 2: <1/2 tr B^2 | J~_a1(z1) J~_c(z2)> = <12>^4/(<12><21>) tr(t_a1 t_c) = -<12>^2 K_a1c
a12s, a13s = sp.symbols('a12 a13')
two_pt = a12s ** 4 / (a12s * (-a12s))
sq23s = sp.Symbol('sq23')                       # [23]
polar_computed = sp.simplify(-sq23s * Nc / (96 * sp.pi ** 2 * a23 ** 2) * two_pt)      # times f_23^c K_c1 = f_123
printed58 = -sq23s * a12s ** 2 * Nc / (a23 ** 2 * 96 * sp.pi ** 2)
ratio58 = sp.simplify(printed58 / polar_computed)
# (S59) forms and its polar part
s59a = -sq23s * a12s * a13s * Nc / (a23 ** 2 * 96 * sp.pi ** 2)
s59b = sq23s * a12s ** 2 * a13s ** 2 * Nc / (96 * sp.pi ** 2 * a23 * a12s * a23 * (-a13s))
ok59eq = sp.simplify(s59a - s59b) == 0
# polar part of (S59) at z3 -> z2: <13> = <12> + <23>
pol59 = sp.series(s59a.subs(a13s, a12s + a23), a23, 0, 0).removeO()
lead59 = sp.simplify(pol59.coeff(a23, -2))
ok59lead = sp.simplify(lead59 - sp.simplify(printed58 * a23 ** 2)) == 0
# colour: f_123 := tr(t1 [t2, t3]) totally antisymmetric; Tr_ad(t1 t2 t3) - Tr_ad(t1 t3 t2) = 2 h f_123  ((23) at n = 3 -> (S59))
okcol = True
for n in (2, 3):
    tb, d, K, Kinv, f, ad = LIE[n]
    for a, b, c in itertools.product(range(d), repeat=3):
        f123 = sum(f[b][c][e] * K[e][a] for e in range(d))
        f231 = sum(f[c][a][e] * K[e][b] for e in range(d))
        A3 = tr(mm(mm(ad[a], ad[b]), ad[c])) - tr(mm(mm(ad[a], ad[c]), ad[b]))
        okcol &= f123 == f231 and A3 == 2 * HV[n] * f123
# (23) at n = 3 summed over S_2, in symbols: <ij> antisymmetric, [32] = -[23]
br = {(1, 2): a12s, (1, 3): a13s, (2, 3): a23}


def ang(i, j):
    return br[(i, j)] if i < j else -br[(j, i)]


def sqb(i, j):
    return sq23s if (i, j) == (2, 3) else -sq23s


ff123 = sp.Symbol('f123')
tot23 = 0
for (i, j), colour in (((2, 3), 'A'), ((3, 2), 'B')):
    term = sqb(i, j) * ang(1, i) ** 2 * ang(1, j) ** 2 / (ang(i, j) * ang(1, i) * ang(i, j) * ang(j, 1)) / (192 * sp.pi ** 2)
    tot23 += term * (sp.Symbol('TrA') if colour == 'A' else sp.Symbol('TrB'))
# Tr_ad(t1 t2 t3) - Tr_ad(t1 t3 t2) = 2 h f123: substitute TrA = Tr(t1t2t3), TrB = Tr(t1t3t2) = TrA - 2 h f123
tot23 = sp.simplify(tot23.subs(sp.Symbol('TrB'), sp.Symbol('TrA') - 2 * hv * ff123))
ok23 = sp.simplify(tot23 - s59b.subs(Nc, hv) * ff123) == 0
CHK['34 (S57)'] = okS57
CHK['34 (S58) sign differs'] = sp.simplify(ratio58 + 1) == 0
CHK['34 (S59) = (23), polar = (S58)'] = ok59eq and ok59lead and okcol and ok23
out("(2204 row 34) (S57) from (8) with [23] = -2 eps lt2 lt3 (eps_12 = +1): -[23] h f J~/(96 pi^2 <23>^2): %s; (S50) at n = 2 gives "
    "<1/2 tr B^2|J~_a J~_b> = %s K_ab, so (S57) x (S50) polar part = %s f_123; printed (S58) %s f_123: ratio %s (FAIL recorded); "
    "(S59) two forms equal: %s; (S59) polar part at z3 -> z2 = printed (S58): %s; f_123 cyclic and Tr_ad(t1[t2,t3]) = 2h f_123 "
    "(sl(2), sl(3), all triples): %s; (23) at n = 3 summed over S_2 = (S59): %s"
    % (okS57, two_pt, polar_computed, printed58, ratio58, ok59eq, ok59lead, okcol, ok23))

for ln in OUT:
    print(ln)
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT CP 2204 assoc: row 5 (6)-(8) PASS; row 7 (9)-(11) PASS; row 13 (17) vs (8), (21), 2201 (1.2.2) PASS; row 14 (18) FAIL recorded "
      "(needs -C/(2 pi i z)); row 33 (S54) PASS (proportionality); row 34 (S57) PASS, (S58) FAIL recorded (sign), (S59) = (23) PASS; "
      "replay %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
