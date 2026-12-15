#!/usr/bin/env python3
"""Fernandez arXiv:2302.14292 (one-loop JJ, JtJ OPEs from Koszul duality): MAP rows F9, F10, F11, F14, F16, F22-F27, F29.

Independent engine (exact sympy):
  Grassmann algebra of the (0,2)-form propagator numerators eps Abar dAbar dAbar (34), restriction dzb1 = dzb2 = dzb0;
  Feynman parameters 1/(P^A Q^B) = (A+B-1)!/((A-1)!(B-1)!) int t^{A-1}(1-t)^{B-1} (tP+(1-t)Q)^{-A-B};
  shift U = Y - tX - (1-t)W (resp. X - tZ - (1-t)W), projection on U(1)^3 phase-invariant monomials,
  int_{C^3} prod|u_i|^{2n_i} (|U|^2+M)^{-S} d^6U = (-2 pi i)^3 prod n_i! (S-4-sum n)!/(S-1)! M^{3+sum n-S},
  d^6U = prod_i du^i dubar^i, du dubar = -i dr dtheta (as (50)).
M_{k1k2l1l2}(chi = z(x^1)^r(x^2)^s, A = (y^1)^m(y^2)^n dyb^0) is computed from (24) with derivative factors D_{k}, D_{l}.
"""
import sympy as sp
from math import factorial as fac, comb
from itertools import product

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)

# ------------------------------------------------------------------ Grassmann algebra
GEN = ['dzb0', 'dx0', 'dxb0', 'dx1', 'dxb1', 'dx2', 'dxb2', 'dy0', 'dyb0', 'dy1', 'dyb1', 'dy2', 'dyb2']
POS = {g: i for i, g in enumerate(GEN)}

def wedge(f, g):
    out = {}
    for k1, c1 in f.items():
        for k2, c2 in g.items():
            if set(k1) & set(k2):
                continue
            arr = [POS[x] for x in k1 + k2]
            inv = sum(1 for i in range(len(arr)) for j in range(i + 1, len(arr)) if arr[i] > arr[j])
            key = tuple(sorted(k1 + k2, key=lambda x: POS[x]))
            out[key] = out.get(key, 0) + (-1) ** inv * c1 * c2
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}

def fadd(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}

def lin(pairs):
    return fadd(*[{(g,): c} for c, g in pairs if c != 0])

def coef(F, order):
    arr = [POS[x] for x in order]
    inv = sum(1 for i in range(len(arr)) for j in range(i + 1, len(arr)) if arr[i] > arr[j])
    return sp.expand((-1) ** inv * F.get(tuple(sorted(order, key=lambda x: POS[x])), 0))

def Nform(Ab, dAb):
    out = {}
    for (a, b, c), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
        out = fadd(out, {k: s * Ab[a] * v for k, v in wedge(dAb[b], dAb[c]).items()})
    return out

zb1, zb2, zb0 = sp.symbols('zb1 zb2 zb0')
X = sp.symbols('x0 x1 x2'); XB = sp.symbols('xb0 xb1 xb2')
Y = sp.symbols('y0 y1 y2'); YB = sp.symbols('yb0 yb1 yb2')
N1 = Nform([zb1 - XB[0], -XB[1], -XB[2]], [lin([(1, 'dzb0'), (-1, 'dxb0')]), lin([(-1, 'dxb1')]), lin([(-1, 'dxb2')])])
N2 = Nform([XB[i] - YB[i] for i in range(3)], [lin([(1, 'dxb%d' % i), (-1, 'dyb%d' % i)]) for i in range(3)])
N3 = Nform([YB[0] - zb2, YB[1], YB[2]], [lin([(1, 'dyb0'), (-1, 'dzb0')]), lin([(1, 'dyb1')]), lin([(1, 'dyb2')])])
P3 = wedge(wedge(N1, N2), N3)
bracket = XB[1] * YB[2] - XB[2] * YB[1]
c35 = coef(P3, ['dzb0', 'dxb0', 'dxb1', 'dxb2', 'dyb1', 'dyb2'])
others = [k for k in P3 if 'dzb0' in k and 'dyb0' not in k and k != tuple(sorted(['dzb0', 'dxb0', 'dxb1', 'dxb2', 'dyb1', 'dyb2'], key=lambda x: POS[x]))]
rec('F11', sp.expand(c35 - 8 * bracket * (zb1 - zb2)) == 0 and not others)
print("F11 (34)->(35): coefficient of dzb0 dxb0 dxb1 dxb2 dyb1 dyb2 =", sp.factor(c35), "= 8[xb,yb]zb12; no other dzb0-terms without dyb0:", not others, OK['F11'])
one = lambda c, *g: {tuple(g): c}
F = wedge(wedge(wedge(wedge(wedge(wedge(N1, one(X[0] * X[2])), one(1, 'dx0', 'dx1', 'dx2')), N2), one(1, 'dy0', 'dy1', 'dy2')),
                one(Y[1], 'dyb0')), N3)
o1 = ['dzb0'] + ['dx0', 'dxb0', 'dx1', 'dxb1', 'dx2', 'dxb2'] + ['dy0', 'dyb0', 'dy1', 'dyb1', 'dy2', 'dyb2']
o2 = ['dzb0'] + ['dx0', 'dx1', 'dx2', 'dxb0', 'dxb1', 'dxb2'] + ['dy0', 'dy1', 'dy2', 'dyb0', 'dyb1', 'dyb2']
s1, s2 = coef(F, o1), coef(F, o2)
target = -8 * X[0] * X[2] * Y[1] * bracket * (zb1 - zb2)
rec('F10', sp.expand(s1 - target) == 0 and sp.expand(s2 - target) == 0)
print("F10 (31)->(32): P chi d3X P d3Y (y1 dyb0) P = dzb0 d6X d6Y x0 x2 y1 [xb,yb] zb12 * (-8)  [d6X = prod dx^i dxb^i or d3X d3Xb]:", OK['F10'])
print("F10 prefactor: (1/2)^2 (1/2 pi i)^2 (1/4 pi^2)^3 from (24),(26); overall sign -1 from the form reordering")

# ------------------------------------------------------------------ Feynman / radial engine
t = sp.Symbol('t')
z1, z2, z0, h, hb, Q = sp.symbols('z1 z2 z0 h hb Q')
U = sp.symbols('u0 u1 u2'); UB = sp.symbols('ub0 ub1 ub2')
TPI = -2 * sp.pi * sp.I

def beta(a, b):
    assert a >= 0 and b >= 0, (a, b)
    return sp.Rational(fac(a) * fac(b), fac(a + b + 1))

def tint(poly_t, a, b):
    P = sp.Poly(sp.expand(poly_t), t)
    return sum(c * beta(a + k, b) for (k,), c in P.terms())

def gauss(num, sub, A, B, keep_t=False):
    S = A + B
    pre = sp.Rational(fac(S - 1), fac(A - 1) * fac(B - 1))
    P = sp.Poly(sp.expand(num.subs(sub, simultaneous=True)), *U, *UB)
    acc = {}
    for mon, c in P.terms():
        p, q = mon[:3], mon[3:]
        if p != q:
            continue
        g = S - 3 - sum(p)
        assert g >= 1
        rad = TPI ** 3 * sp.prod([fac(k) for k in p]) * sp.Rational(fac(g - 1), fac(S - 1))
        val = pre * rad * (c * t ** (A - 1 - g) * (1 - t) ** (B - 1 - g) if keep_t else tint(c, A - 1 - g, B - 1 - g))
        acc[g] = acc.get(g, 0) + val
    return {g: sp.expand(v) for g, v in acc.items() if sp.expand(v) != 0}

W, WB, Z, ZB = (z2, 0, 0), (zb2, 0, 0), (z1, 0, 0), (zb1, 0, 0)
subY = {**{Y[i]: U[i] + t * X[i] + (1 - t) * W[i] for i in range(3)}, **{YB[i]: UB[i] + t * XB[i] + (1 - t) * WB[i] for i in range(3)}}
subX = {**{X[i]: U[i] + t * Z[i] + (1 - t) * W[i] for i in range(3)}, **{XB[i]: UB[i] + t * ZB[i] + (1 - t) * WB[i] for i in range(3)}}

def full_I(num, kA, lB):
    ys = gauss(num, subY, 3, lB)
    tot = 0
    for E, cx in ys.items():
        for E2, c2 in gauss(cx, subX, kA, E).items():
            tot += c2 * Q ** (-E2)
    return sp.expand(tot), ys

def numer(r, s, m, n, k1, k2, l1, l2):
    return X[0] * bracket * X[1] ** r * XB[1] ** k1 * X[2] ** s * XB[2] ** k2 * Y[1] ** m * YB[1] ** l1 * Y[2] ** n * YB[2] ** l2

def Mel(r, s, m, n, k1, k2, l1, l2):
    """M from (24): (1/2)^2(1/2pi i)^2(1/4pi^2)^3 * (-8 zb12) * D-factor * I ; returns (M1, M2) of M = -(1/16pi^2)(M1 z0/z12 + M2/2) dzb0"""
    k, l = k1 + k2, l1 + l2
    I, _ = full_I(numer(r, s, m, n, k1, k2, l1, l2), 3 + k, 3 + l)
    dfac = sp.Rational(fac(2 + k) * fac(2 + l), 4 * fac(k1) * fac(k2) * fac(l1) * fac(l2))
    M = -sp.Rational(1, 4) * (1 / (2 * sp.pi * sp.I)) ** 2 * (1 / (4 * sp.pi ** 2)) ** 3 * 8 * dfac * hb * I
    M = sp.expand(M.subs({z1: z0 + h / 2, z2: z0 - h / 2, Q: h * hb}))
    assert sp.expand(M.subs({z0: 0, h: 1}) - M.subs({z0: 0, h: 2})) == 0
    M1 = sp.nsimplify(sp.expand(-16 * sp.pi ** 2 * M.coeff(z0) * h))
    M2 = sp.nsimplify(sp.expand(-32 * sp.pi ** 2 * M.subs(z0, 0)))
    assert sp.expand(M + (M1 * z0 / h + M2 / 2) / (16 * sp.pi ** 2)) == 0
    return M1, M2, I

# ------------------------------------------------------------------ F14: (48)-(53)
I0, ys0 = full_I(numer(0, 1, 1, 0, 0, 0, 0, 0), 3, 3)
pre48 = sp.Rational(fac(5), fac(2) ** 2)
inv49 = [mon for mon in sp.Poly(sp.expand(numer(0, 1, 1, 0, 0, 0, 0, 0).subs(subY, simultaneous=True)), *U, *UB).terms() if mon[0][:3] == mon[0][3:]]
inv49c = sp.factor(sum(c * sp.prod([U[i] ** e for i, e in enumerate(m[:3])]) * sp.prod([UB[i] ** e for i, e in enumerate(m[3:])]) for m, c in inv49))
r0, r1, r2, Ms = sp.symbols('r0 r1 r2 M', positive=True)
rint = sp.integrate(sp.integrate(sp.integrate(r1 / (r0 + r1 + r2 + Ms) ** 6, (r0, 0, sp.oo)), (r1, 0, sp.oo)), (r2, 0, sp.oo))
step50 = sp.simplify(-pre48 * TPI ** 3 * rint.subs(Ms, t * (1 - t)) * t ** 2 * (1 - t) ** 2)   # coefficient of x0|x2|^2/|X-W|^4 (t-integrand)
pre51 = sp.simplify(sp.integrate(step50, (t, 0, 1)) * sp.Rational(fac(4), fac(2) * fac(1)))
step52 = sp.integrate(t ** 2 * (1 - t) * (t * z1 + (1 - t) * z2) / (t * (1 - t)), (t, 0, 1)) * pre51 * TPI ** 3 * sp.Rational(fac(1), fac(4))
target53 = -TPI ** 6 / (fac(2) ** 3 * 6) * (3 * z0 + h / 2) / Q
rec('F14', pre48 == 30 and sp.expand(inv49c + X[0] * X[2] * XB[2] * U[1] * UB[1]) == 0
    and sp.simplify(rint - 1 / (120 * Ms ** 2)) == 0
    and sp.simplify(pre51 + fac(4) * TPI ** 3 / fac(2) ** 3) == 0
    and sp.expand(step52 / Q - (-TPI ** 6 / (fac(2) ** 3 * Q)) * (z1 / 3 + z2 / 6)) == 0
    and sp.expand(sp.expand(step52 / Q).subs({z1: z0 + h / 2, z2: z0 - h / 2}) - target53) == 0
    and sp.expand(I0.subs({z1: z0 + h / 2, z2: z0 - h / 2}) - target53) == 0)
print("F14: (48) 5!/(2!)^2 =", pre48, "; (49) invariant piece =", inv49c, "(x2 xb2 = |x^2|^2, u1 ub1 = |y~^1|^2)")
print("F14: (50) int r_1/(sum r+M)^6 =", rint, "(printed r_2: same by symmetry); (51) prefactor =", pre51, "= -4!(-2pi i)^3/(2!)^3")
print("F14: (52) =", sp.factor(step52 / Q), "; (53) I =", sp.factor(I0.subs({z1: z0 + h / 2, z2: z0 - h / 2})), OK['F14'])

# ------------------------------------------------------------------ F10 value (36), F9, F22
M1a, M2a, _ = Mel(0, 1, 1, 0, 0, 0, 0, 0)
M1b, M2b, _ = Mel(1, 0, 0, 1, 0, 0, 0, 0)
M36 = -(M1a * z0 / h + M2a / 2) / (16 * sp.pi ** 2)
rec('F10', sp.expand(M36 - (3 * z0 / h + sp.Rational(1, 2)) / (96 * sp.pi ** 2)) == 0)
print("F10 (32)->(36): M_0000(x0x2, y1 dyb0) =", sp.factor(M36), "dzb0 = (1/96pi^2)(3z0/z12+1/2)dzb0", OK['F10'])
print("F22: M_0000(x0x1, y2 dyb0) = -M_0000(x0x2, y1 dyb0):", M1b == -M1a and M2b == -M2a)
nz9 = []
for kk in product(range(3), repeat=4):
    for args in [(0, 1, 1, 0), (1, 0, 0, 1)]:
        try:
            m1, m2, _ = Mel(*args, *kk)
        except AssertionError:
            m1, m2 = 'div', 'div'
        if (m1, m2) != (0, 0):
            nz9.append((args, kk))
rec('F9', nz9 == [((0, 1, 1, 0), (0, 0, 0, 0)), ((1, 0, 0, 1), (0, 0, 0, 0))])
print("F9: (k1,k2,l1,l2) in {0,1,2}^4 with nonzero M for J[0,1]J[1,0] and Jt[1,0]J[0,1] test functions:", nz9, OK['F9'])

# ------------------------------------------------------------------ F23-F27
z1s, z2s, xs = sp.symbols('Z1 Z2 xs')
def dfactor_check(k1, k2):
    ZZ = sp.symbols('q1 q2')
    nrm = (z1s - X[0]) * (zb1 - XB[0]) + (ZZ[0] - X[1]) * (0 - XB[1]) + (ZZ[1] - X[2]) * (0 - XB[2])
    d = sp.diff(nrm ** -3, ZZ[0], k1, ZZ[1], k2) / (fac(k1) * fac(k2))
    d = d.subs({ZZ[0]: 0, ZZ[1]: 0})
    n0 = nrm.subs({ZZ[0]: 0, ZZ[1]: 0})
    return sp.simplify(d - sp.Rational(fac(2 + k1 + k2), 2 * fac(k1) * fac(k2)) * XB[1] ** k1 * XB[2] ** k2 * n0 ** (-3 - k1 - k2)) == 0
rec('F23', all(dfactor_check(a, b) for a in range(3) for b in range(3)))
print("F23 (60)-(61): D_{k1k2}|Z-X|^-6 = (2+k)!/(2 k1!k2!) (xb1)^k1 (xb2)^k2 |Z-X|^{-6-2k}, k1,k2<=2:", OK['F23'], "; times the (32) form factor gives (60)")

def sum_ac(m, n, l1, l2):
    out = []
    for a in range(0, min(m, l1) + 1):
        for c in range(1, min(n, l2 + 1) + 1):
            out.append((a, c, comb(l1, a) * comb(l2, c - 1) * comb(m, a) * comb(n, c)))
    for a in range(1, min(m, l1 + 1) + 1):
        for c in range(0, min(n, l2) + 1):
            out.append((a, c, -comb(l1, a - 1) * comb(l2, c) * comb(m, a) * comb(n, c)))
    return out

def printed_Y(r, s, m, n, k1, k2, l1, l2):
    l = l1 + l2
    acc = {}
    for a, c, w in sum_ac(m, n, l1, l2):
        E = 3 + l - a - c
        val = w * sp.Rational(fac(a) * fac(c) * fac(m + n - a - c) * fac(a + c - 1) * fac(2 + l - a - c), 2 * fac(2 + l) * fac(m + n)) * TPI ** 3 \
            * X[0] * X[1] ** (r + m - a) * XB[1] ** (k1 + l1 + 1 - a) * X[2] ** (s + n - c) * XB[2] ** (k2 + l2 + 1 - c)
        acc[E] = acc.get(E, 0) + val
    return {E: sp.expand(v) for E, v in acc.items() if sp.expand(v) != 0}

def printed_X(r, s, m, n, k1, k2, l1, l2, a, c):
    k, l = k1 + k2, l1 + l2
    C = fac(2 + k) * fac(1 + l - a - c) * z1 + fac(1 + k) * fac(2 + l - a - c) * z2
    return TPI ** 3 / Q * sp.Rational(fac(r + m - a) * fac(s + n - c), fac(2 + k) * fac(2 + l - a - c) * fac(2 + m + r + n + s - a - c)) * C

ok24 = ok26 = ok27 = True
ok24t = True
cases = [c for c in product(range(3), repeat=8) if c[0] + c[2] == c[4] + c[6] + 1 and c[1] + c[3] == c[5] + c[7] + 1]
cases = [c for c in cases if sum(c) <= 7][:60]
for cs in cases:
    r, s, m, n, k1, k2, l1, l2 = cs
    l = l1 + l2
    ys_t = gauss(numer(*cs), subY, 3, 3 + l, keep_t=True)
    ok24t &= all(sp.Poly(sp.expand(v), t).degree() >= 0 for v in ys_t.values())
    ys = gauss(numer(*cs), subY, 3, 3 + l)
    py = printed_Y(*cs)
    ok24 &= set(ys) == set(py) and all(sp.expand(ys[E] - py[E]) == 0 for E in ys)
    for a, c, w in sum_ac(m, n, l1, l2):
        mono = X[0] * X[1] ** (r + m - a) * XB[1] ** (k1 + l1 + 1 - a) * X[2] ** (s + n - c) * XB[2] ** (k2 + l2 + 1 - c)
        xi = gauss(mono, subX, 3 + k1 + k2, 3 + l - a - c)
        val = sum(v * Q ** (-E) for E, v in xi.items())
        ok26 &= sp.expand(val - printed_X(*cs, a, c)) == 0
rec('F24', ok24); rec('F25', ok24); rec('F26', ok26)
print("F24/F25 (C.3)-(C.6): Y-step (Feynman (5+l)!/(2!(2+l)!), phase projection a=b,c=d+1 / a=b+1,c=d, t-integral) = printed (64) x (65) integrand,", len(cases), "cases:", ok24)
print("F26 (66)-(67): X-step of each (65) monomial = printed I_C3 with C(z1,z2),", len(cases), "cases:", ok26)
viol, zero_sel, nonzero = [], [], 0
for cs in product(range(2), repeat=8):
    r, s, m, n, k1, k2, l1, l2 = cs
    try:
        I, _ = full_I(numer(*cs), 3 + k1 + k2, 3 + l1 + l2)
    except AssertionError:
        I = 'div'
    sel = (m + r == k1 + l1 + 1 and n + s == k2 + l2 + 1)
    if I != 0 and not sel:
        viol.append(cs)
    if I != 0:
        nonzero += 1
    if I == 0 and sel:
        zero_sel.append(cs)
rec('F27', not viol)
print("F27: I != 0 => m+r = k1+l1+1 and n+s = k2+l2+1, all 256 cases in {0,1}^8:", not viol, "; nonzero:", nonzero,
      "; selected but vanishing (Sigma_ac cancels):", zero_sel)

# ------------------------------------------------------------------ colour algebra
def sl(nn):
    mats = []
    for i in range(nn):
        for j in range(nn):
            if i != j:
                E = sp.zeros(nn); E[i, j] = 1; mats.append(E)
    for i in range(nn - 1):
        E = sp.zeros(nn); E[i, i] = 1; E[i + 1, i + 1] = -1; mats.append(E)
    dim = len(mats)
    B = sp.Matrix([[M[i, j] for M in mats] for i in range(nn) for j in range(nn)])
    f = [[[0] * dim for _ in range(dim)] for _ in range(dim)]          # f[c][a][b] = f^c_{ab}
    for a in range(dim):
        for b in range(dim):
            C = mats[a] * mats[b] - mats[b] * mats[a]
            sol = B.solve_least_squares(sp.Matrix([C[i, j] for i in range(nn) for j in range(nn)]))
            for c in range(dim):
                f[c][a][b] = sol[c]
    kap = sp.Matrix(dim, dim, lambda a, b: sum(f[e][a][d] * f[d][b][e] for d in range(dim) for e in range(dim)))
    K = 2 * nn * kap.inv()                                             # (39) with h^vee = nn
    return dim, f, K

colour = {}
for nn in (2, 3):
    dim, f, K = sl(nn)
    hv = nn
    ok39 = all(sum(K[a, b] * f[e][a][d] * f[d][b][c] for a in range(dim) for b in range(dim) for d in range(dim)) == (2 * hv if e == c else 0)
               for e in range(dim) for c in range(dim))
    def G(a, b, c, d):            # K^{ef} f^d_{ae} f^c_{bf}
        return sum(K[e, g] * f[d][a][e] * f[c][b][g] for e in range(dim) for g in range(dim))
    Gt = {(a, b, c, d): G(a, b, c, d) for a in range(dim) for b in range(dim) for c in range(dim) for d in range(dim)}
    ok37 = all(sum(Gt[a, b, c, d] * f[l][c][d] for c in range(dim) for d in range(dim)) == hv * f[l][a][b]
               for a in range(dim) for b in range(dim) for l in range(dim))
    ok38 = all(sum(Gt[a, b, c, d] * f[l][d][c] for c in range(dim) for d in range(dim)) == -hv * f[l][a][b]
               for a in range(dim) for b in range(dim) for l in range(dim))
    anti = any(Gt[a, b, c, d] - Gt[a, b, d, c] != 0 for a in range(dim) for b in range(dim) for c in range(dim) for d in range(dim))
    colour[nn] = (ok39, ok37, ok38, anti)
    print("colour sl%d: (39) K^{ab}f^e_{ad}f^d_{bc} = 2h^v delta:" % nn, ok39, "; K^{ef}f^d_{ae}f^c_{bf}f^l_{cd} = +h^v f^l_{ab}:", ok37,
          "; with f^l_{dc} as in (38): -h^v f^l_{ab}:", ok38, "; K(f^d_{ae}f^c_{bf} - f^c_{ae}f^d_{bf}) != 0:", anti)

# ------------------------------------------------------------------ F16, F22: residues
e = sp.Symbol('e')                                                   # z12
Op = sp.symbols('C R1 R2 S dS Tt')    # C = :J_c Jt_d: (colour G^{cd}), R2 = :J_d Jt_c: (G^{cd}), S = G f Jt, dS = G f dJt
def res_anomaly(M1, M2):
    m = M1 * z0 / e + M2 / 2
    C_, R1, R2, S, dS, _ = Op
    first = (S - e / 2 * dS) / e + R1                                # J_c(z1)Jt_d(z2), z2 = z0 - e/2
    second = (S - e / 2 * dS) / e + (R2 + dS)                        # Jt_c(z1)J_d(z2) = f Jt(z2)/e + :Jt_c J_d:, :Jt_c J_d: = :J_d Jt_c: + f dJt
    return sp.expand(sp.residue(sp.expand(m * (first + second)), e, 0))
resA = res_anomaly(M1a, M2a)
al, be = sp.symbols('alpha beta')
Jt, dJt, d2Jt, CC = sp.symbols('Jt dJt d2Jt CC')
ans = (z0 + e / 2) * (al * CC / e + be * (Jt - e / 2 * dJt + e ** 2 / 8 * d2Jt) / e ** 2 + be / 2 * (dJt - e / 2 * d2Jt) / e)
resT = sp.expand(sp.residue(sp.expand(ans), e, 0))
anomaly = -resA / (16 * sp.pi ** 2)                                  # (1/2 pi i) int d2z0 [...], d2z0 = dz0 dzb0
C_, R1, R2, S, dS, _ = Op
an37 = sp.expand(anomaly.subs({R1: CC / 2, R2: CC / 2, S: Jt * 2}))  # R1+R2 = C^{cd}:J_cJt_d:, S = G f Jt = h^v f Jt (h^v=2 placeholder)
sol = sp.solve([sp.expand(resT - an37).coeff(z0).coeff(CC), sp.expand(resT - an37).subs(z0, 0).coeff(Jt)], [al, be])
alpha_v, beta_v = sol[al], sol[be] / 2
rec('F16', sp.expand(anomaly.coeff(dS)) == 0 and sp.expand(anomaly - (3 * z0 * (R1 + R2) + S) / (96 * sp.pi ** 2)) == 0
    and colour[2][1] and colour[3][1])
print("F16 (37): residue of both orderings = (1/96pi^2)(3 z0 (G^{cd}+G^{dc}):J_cJt_d: + G^{cd}f^l_{cd}Jt_l), dJt cancels:", sp.expand(anomaly.coeff(dS)) == 0,
      "; G f = +h^v f (sl2, sl3); (38) LHS with f^l_{dc} = -h^v f (intermediate sign slip, (40) correct):", OK['F16'])
rec('F22a', sp.simplify(alpha_v - 1 / (32 * sp.pi ** 2)) == 0 and sp.simplify(beta_v - 1 / (48 * sp.pi ** 2)) == 0)
print("(43)-(44): alpha =", alpha_v, ", beta/h^v =", beta_v, "; alpha = -3/(2(2pi i)^2 12):", sp.simplify(alpha_v + sp.Rational(3, 2) / ((2 * sp.pi * sp.I) ** 2 * 12)) == 0, OK['F22a'])
# Jt J: (54) Jt_c(z1)Jt_d(z2) K f^d_{ae} f^c_{bf} M, Jt Jt regular
for args, sgn in [((0, 1, 1, 0), 1), ((1, 0, 0, 1), -1)]:
    m1, m2, _ = Mel(*args, 0, 0, 0, 0)
    coefJt = -m1 / (16 * sp.pi ** 2)
    rec('F22', sp.simplify(coefJt - sgn * alpha_v) == 0)
    print("F22 Jt_b%s J_a%s ~ (%s)/(z-w) K f f :JtJt:  (alpha*%d)" % ([args[0], args[1]], [args[2], args[3]], coefJt, sgn), OK['F22'])
OK['F22'] = OK['F22'] and OK.pop('F22a')

# ------------------------------------------------------------------ F29: general OPE, asymmetric test J_b[0,2] J_a[1,0]
kl = ((0, 0), (0, 1)); lk = ((0, 1), (0, 0))
m1kl, m2kl, _ = Mel(0, 2, 1, 0, *kl[0], *kl[1])
m1lk, m2lk, _ = Mel(0, 2, 1, 0, *lk[0], *lk[1])
def printed_M1(r, s, m, n, k1, k2, l1, l2):
    k, l = k1 + k2, l1 + l2
    tot = 0
    for a, c, w in sum_ac(m, n, l1, l2):
        tot += w * sp.Rational(fac(m + n - a - c) * fac(a + c - 1) * fac(a) * fac(c) * fac(r + m - a) * fac(s + n - c) * fac(1 + k) * fac(1 + l - a - c),
                               fac(m + n) * fac(1 + m + r + n + s - a - c))
    return tot / (fac(k1) * fac(k2) * fac(l1) * fac(l2))
pm_kl, pm_lk = printed_M1(0, 2, 1, 0, 0, 0, 0, 1), printed_M1(0, 2, 1, 0, 0, 1, 0, 0)
print("F29: J_b[0,2]J_a[1,0]: M1^{k=(0,0),l=(0,1)} =", m1kl, "(printed formula", pm_kl, "); M1^{k=(0,1),l=(0,0)} =", m1lk, "(printed formula", pm_lk, ")")
print("F29: :J_c[k]Jt_d[l]: coefficient from (29) + (J<->Jt) term: K(f^d_{ae}f^c_{bf} M1^{kl} + f^c_{ae}f^d_{bf} M1^{lk}); printed K(f^c_{ae}f^d_{bf} M1^{kl} + f^d_{ae}f^c_{bf} M1^{lk})")
print("F29: :Jt_c[k]Jt_d[l]: coefficient from (54): K f^d_{ae}f^c_{bf} M1^{kl}; printed K f^c_{ae}f^d_{bf} M1^{kl}")
diff29 = m1kl != m1lk and colour[2][3] and colour[3][3]
print("F29: difference = (M1^{kl}-M1^{lk}) K(f^d_{ae}f^c_{bf}-f^c_{ae}f^d_{bf}) =", m1kl - m1lk, "x (nonzero colour tensor, sl2 and sl3):", diff29, "-> printed FAIL")
print("F29: double-pole part -M2/(8pi^2) h^v f (1/(z-w)^2 + d/(2(z-w))) Jt: colour G^{cd} f^l_{cd} = h^v f:", colour[2][1] and colour[3][1])
rec('F29_recorded', diff29 and m1kl == pm_kl and m1lk == pm_lk)

print("checks: Grassmann (34)-(35), full form sign (32); Feynman+phase+radial engine for (48)-(53), (C.3)-(C.9); sl2, sl3 colour; Laurent residues in the z0 frame")
rows = ['F9', 'F10', 'F11', 'F14', 'F16', 'F22', 'F23', 'F24', 'F25', 'F26', 'F27']
print("rows PASS:", [r for r in rows if OK.get(r)], "; FAIL:", [r for r in rows if not OK.get(r)])
print("RESULT Fernandez rows: %s (row F29 FAIL recorded: %s)" % ("replay PASS" if all(OK.get(r) for r in rows) and OK['F29_recorded'] else "FAIL", OK['F29_recorded']))
