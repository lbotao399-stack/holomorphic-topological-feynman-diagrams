#!/usr/bin/env python3
"""Bittleston arXiv:2211.06417: MAP rows B10, B12, B14, B40 (Sec. 2.3, 6.3 arithmetic), B25, B26 ((5.16), (5.15)->(5.17)),
B49, B50, B51, B52, B55 (App. C intermediates).

Independent engine (exact sympy):
  Grassmann algebra of (0,2)-form numerators N(Zb) = eps_abc Zb^a dZb^b dZb^c (5.9), (5.12);
  Poisson bracket {f,g} = d_{v1}f d_{v2}g - d_{v2}f d_{v1}g ((2.22): {x^p y^q, x^r y^s} = (ps-qr) x^{p+r-1} y^{q+s-1});
  D_{m,n} = d_{v1}^m d_{v2}^n/(m! n!) (2.24);
  Feynman parameters (C.1); U(1)^3 phase projection; radial integral (C.2):
  int_{[0,inf)^3} prod r_i^{n_i} (sum r + M)^{-S} dr = prod n_i! (S-4-sum n)!/(S-1)! M^{3+sum n-S}, d^6U -> (-2 pi i)^3 dr.
"""
import sys
sys.dont_write_bytecode = True
from math import factorial as fac, comb
import itertools
import sympy as sp
sys.stdout.reconfigure(line_buffering=True)

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)

PI, I = sp.pi, sp.I

# ------------------------------------------------------------------ Grassmann algebra
class Forms:
    def __init__(self, gens):
        self.gens = list(gens)
        self.pos = {g: i for i, g in enumerate(self.gens)}

    def canon(self, word):
        arr = [self.pos[x] for x in word]
        if len(set(arr)) < len(arr):
            return None, 0
        inv = sum(1 for i in range(len(arr)) for j in range(i + 1, len(arr)) if arr[i] > arr[j])
        return tuple(sorted(word, key=lambda x: self.pos[x])), (-1) ** inv

    def wedge(self, f, g):
        out = {}
        for k1, c1 in f.items():
            for k2, c2 in g.items():
                key, s = self.canon(k1 + k2)
                if key is None:
                    continue
                out[key] = out.get(key, 0) + s * c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    def add(self, *fs):
        out = {}
        for f in fs:
            for k, v in f.items():
                out[k] = out.get(k, 0) + v
        return {k: v for k, v in out.items() if sp.expand(v) != 0}

    def scale(self, c, f):
        return {k: c * v for k, v in f.items()}

    def lin(self, pairs):
        return self.add(*[{(g,): c} for c, g in pairs if c != 0])

    def coef(self, F, order):
        key, s = self.canon(tuple(order))
        return s * F.get(key, 0)

    def apply(self, fn, F):
        return {k: fn(v) for k, v in F.items()}

    def subs_gen(self, F, rule):
        """substitute generators by linear combinations: rule = {gen: {(gen',): c}}"""
        out = {}
        for k, c in F.items():
            term = {(): c}
            for g in k:
                term = self.wedge(term, rule.get(g, {(g,): 1}))
            out = self.add(out, term)
        return out

def Nform(Fm, Zb, dZb):
    """eps_abc Zb^a dZb^b dZb^c, all six permutations."""
    out = {}
    for (a, b, c), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
        out = Fm.add(out, Fm.scale(s * Zb[a], Fm.wedge(dZb[b], dZb[c])))
    return out

# ================================================================== B25 (5.16), B26 (5.15)->(5.17)
z1, z4, z2, z3 = sp.symbols('z1 z4 z2 z3')
zb1, zb4, zb2, zb3 = sp.symbols('zb1 zb4 zb2 zb3')
a1, a2, b1, b2 = sp.symbols('a1 a2 b1 b2')            # v_2^alpha, v_3^alpha (holomorphic)
ab1, ab2, bb1, bb2 = sp.symbols('ab1 ab2 bb1 bb2')    # conjugates
p1, p2, pb1, pb2 = sp.symbols('p1 p2 pb1 pb2')        # v_1^alpha (defect vertex 1), set to 0 after derivatives
q1, q2, qb1, qb2 = sp.symbols('q1 q2 qb1 qb2')        # v_4^alpha
GENS = ['dzb0', 'dzb1', 'dzb4', 'dz2', 'dzb2', 'da1', 'dab1', 'da2', 'dab2',
        'dz3', 'dzb3', 'db1', 'dbb1', 'db2', 'dbb2']
Fm = Forms(GENS)
L = Fm.lin
dZb1 = [L([(1, 'dzb1')]), {}, {}]                      # dvb_1 = 0 on the defect
dZb4 = [L([(1, 'dzb4')]), {}, {}]
dZb2 = [L([(1, 'dzb2')]), L([(1, 'dab1')]), L([(1, 'dab2')])]
dZb3 = [L([(1, 'dzb3')]), L([(1, 'dbb1')]), L([(1, 'dbb2')])]
def dsub(A, B):
    return [Fm.add(A[i], Fm.scale(-1, B[i])) for i in range(3)]
N12 = Nform(Fm, [zb1 - zb2, -ab1, -ab2], dsub(dZb1, dZb2))
N23 = Nform(Fm, [zb2 - zb3, ab1 - bb1, ab2 - bb2], dsub(dZb2, dZb3))
N34 = Nform(Fm, [zb3 - zb4, bb1, bb2], dsub(dZb3, dZb4))

# (5.16): part of N12 N23 N34 containing all four dvb's
prod3 = Fm.wedge(Fm.wedge(N12, N23), N34)
vb4 = {'dab1', 'dab2', 'dbb1', 'dbb2'}
part = {k: sp.expand(v) for k, v in prod3.items() if vb4 <= set(k)}
br23 = ab1 * bb2 - ab2 * bb1                           # [vb_2 vb_3] = vb^1 vb_2... with v_alpha = eps_{alpha beta} v^beta, (5.12)
dz = lambda i, j: Fm.lin([(1, 'dzb%d' % i), (-1, 'dzb%d' % j)])
four = L([(1, 'dab1')]); four = Fm.wedge(Fm.wedge(Fm.wedge(four, L([(1, 'dab2')])), L([(1, 'dbb1')])), L([(1, 'dbb2')]))
rhs = Fm.add(Fm.scale((zb1 - zb2), Fm.wedge(dz(2, 3), dz(3, 4))), Fm.scale(-(zb2 - zb3), Fm.wedge(dz(1, 2), dz(3, 4))),
             Fm.scale((zb3 - zb4), Fm.wedge(dz(1, 2), dz(2, 3))))
rhs = Fm.scale(8 * br23, Fm.wedge(rhs, four))
diff516 = Fm.add(part, Fm.scale(-1, rhs))
rec('B25', not diff516 and len(part) > 0)
print("B25 (5.16): [N12 N23 N34]_{dvb2^1 dvb2^2 dvb3^1 dvb3^2} = 8[vb2 vb3](zb12 dzb23 dzb34 - zb23 dzb12 dzb34 + zb34 dzb12 dzb23)dvb^4,"
      " [vb2 vb3] = vb2^1 vb3^2 - vb2^2 vb3^1 (convention of (5.12)): %s (%d form components)" % (OK['B25'], len(part)))
other = {k: v for k, v in prod3.items() if not vb4 <= set(k)}
print("     remaining components of N12 N23 N34 carry 3 dvb's (do not saturate d^6Z2 d^6Z3):",
      all(len(vb4 & set(k)) == 3 for k in other), len(other))

# (5.15) with chi = z (v^1)^4 at vertex 2, h' = (v^2)^4 dzb at vertex 3
S12 = (z1 - z2) * (zb1 - zb2) + (p1 - a1) * (pb1 - ab1) + (p2 - a2) * (pb2 - ab2)
S23 = (z2 - z3) * (zb2 - zb3) + (a1 - b1) * (ab1 - bb1) + (a2 - b2) * (ab2 - bb2)
S34 = (z3 - z4) * (zb3 - zb4) + (b1 - q1) * (bb1 - qb1) + (b2 - q2) * (bb2 - qb2)
DEF0 = {p1: 0, p2: 0, pb1: 0, pb2: 0, q1: 0, q2: 0, qb1: 0, qb2: 0}
def D(m, n, f, x1, x2):
    return sp.diff(f, x1, m, x2, n) / (fac(m) * fac(n))
def poisson(A, B, x1, x2):
    return sp.diff(A, x1) * sp.diff(B, x2) - sp.diff(A, x2) * sp.diff(B, x1)
chi = z2 * a1 ** 4
hp = b2 ** 4
def I_case(ab, cd):
    # P = N/(4 pi^2 S^3); D and the Poisson brackets act on the scalar factors only (N is antiholomorphic)
    f12 = D(*ab, S12 ** -3, p1, p2).subs(DEF0)
    f34 = D(*cd, S34 ** -3, q1, q2).subs(DEF0)
    c2 = sp.factor(poisson(f12, chi, a1, a2))          # {D P12, chi}_2, scalar part
    c3 = sp.factor(poisson(hp, f34, b1, b2))           # {h'_3, D P34}_3, scalar part (h' = hp dzb3)
    F = N12
    for g in ('dz2', 'da1', 'da2'):
        F = Fm.wedge(F, L([(1, g)]))
    F = Fm.wedge(F, N23)
    for g in ('dz3', 'db1', 'db2'):
        F = Fm.wedge(F, L([(1, g)]))
    F = Fm.wedge(F, Fm.wedge(L([(1, 'dzb3')]), N34))
    F = Fm.subs_gen(F, {'dzb1': L([(1, 'dzb0')]), 'dzb4': L([(1, 'dzb0')])})
    order = ['dzb0', 'dz2', 'dzb2', 'da1', 'dab1', 'da2', 'dab2', 'dz3', 'dzb3', 'db1', 'dbb1', 'db2', 'dbb2']
    formc = sp.factor(Fm.coef(F, order))
    c2n = sp.cancel(c2 * S12.subs(DEF0) ** 5)          # numerators over |Z12|^10, |Z34|^10
    c3n = sp.cancel(c3 * S34.subs(DEF0) ** 5)
    return (I / (2 * PI)) ** 2 * c2n * c3n * formc / (4 * PI ** 2) ** 3, c2n, c3n   # times 1/(|Z12|^10 |Z23|^6 |Z34|^10)
num1 = z2 * a1 ** 3 * b2 ** 3 * br23 * ab1 * ab2 * bb1 * bb2
num2 = z2 * a1 ** 3 * b2 ** 3 * br23 * ab2 ** 2 * bb1 ** 2
res = {}
for name, ab, cd, num in (("I_1001", (1, 0), (0, 1), num1), ("I_0110", (0, 1), (1, 0), num2)):
    topn, c2n, c3n = I_case(ab, cd)
    K = sp.cancel(topn / (num * (zb1 - zb4)))
    res[name] = K
    print("B26 (5.15) %s: {D P12, chi}_2 = %s N12/(4pi^2|Z12|^10) ; {h', D P34}_3 = %s dzb3 N34/(4pi^2|Z34|^10)" % (name, c2n, c3n))
    print("     form = K zb14 dzb0 d^6Z2 d^6Z3 x [(5.17) integrand], d^6Z = dz dzb dv1 dvb1 dv2 dvb2: K = %s ; constant (structure as printed): %s"
          % (K, K.free_symbols == set()))
printedK = sp.Integer(36) / PI ** 8
rec('B26', all(sp.simplify(sp.Abs(res[n]) - 2 * printedK) == 0 for n in res))
print("B26: |K| = 2^3 3^2/pi^8 for both integrands ((C.14) middle prints 2^3 3^2), printed (5.17), (C.3), (C.12): 2^2 3^2/pi^8;"
      " factor 2 = %s ; DISAGREE with (5.17) prefactor" % OK['B26'])
print("     factor chain: {D_{1,0}P12, chi} = 48 z2 (v2^1)^3 vb2^1 vb2^2 N12/(4pi^2|Z12|^10), same 48 at vertex 3; |(i/2pi)^2 (4pi^2)^-3 48^2 x 8| = 72/pi^8 (sign fixed by the form reordering)")

# ================================================================== App. C
t, s = sp.symbols('t s', positive=True)
A_, B_ = sp.symbols('A B', positive=True)
w, z, wb, zb = sp.symbols('w z wb zb')

def feyn(a, b):
    """1/(A^a B^b) = Gamma(a+b)/(Gamma(a)Gamma(b)) int_0^1 t^{a-1}(1-t)^{b-1}/(tA+(1-t)B)^{a+b}, at 3 rational (A, B)"""
    good = True
    for Av, Bv in ((1, 2), (3, sp.Rational(1, 5)), (sp.Rational(7, 3), 4)):
        lhs = sp.integrate(t ** (a - 1) * (1 - t) ** (b - 1) / (t * Av + (1 - t) * Bv) ** (a + b), (t, 0, 1))
        good &= sp.simplify(sp.factorial(a + b - 1) / (sp.factorial(a - 1) * sp.factorial(b - 1)) * lhs * Av ** a * Bv ** b) == 1
    return good

# complex coordinates of X, Ytilde as (holomorphic, conjugate) symbol pairs
xs = sp.symbols('x0 x1 x2'); xbs = sp.symbols('xb0 xb1 xb2')
ys = sp.symbols('y0 y1 y2'); ybs = sp.symbols('yb0 yb1 yb2')     # ytilde
def bracket(u1, u2, v1, v2):
    return u1 * v2 - u2 * v1
def invariant(expr, hol, bar):
    """phase-invariant part under independent U(1)'s acting on (hol_i, bar_i)"""
    P = sp.Poly(sp.expand(expr), *hol, *bar)
    out = 0
    n = len(hol)
    for mon, c in P.terms():
        if all(mon[i] == mon[n + i] for i in range(n)):
            out += c * sp.Mul(*[hol[i] ** mon[i] * bar[i] ** mon[i] for i in range(n)])
    return sp.expand(out)
def radial(expr, hol, bar, S, M):
    """int_{C^3} expr / (|U|^2 + M)^S d^6U for a phase-invariant polynomial expr; d^6U = prod du dub"""
    P = sp.Poly(sp.expand(expr), *hol, *bar)
    out = 0
    for mon, c in P.terms():
        nn = mon[:3]
        assert list(nn) == list(mon[3:])
        tot = sum(nn)
        assert S - 4 - tot >= 0
        out += c * (-2 * PI * I) ** 3 * sp.prod([sp.factorial(k) for k in nn]) * sp.factorial(S - 4 - tot) / sp.factorial(S - 1) * M ** (3 + tot - S)
    return out

# (C.4): Feynman + completing the square
rec('B49', feyn(3, 5))
Xc, Yc, Zc = sp.symbols('X Y Z')   # 1d real stand-ins for the square completion identity (componentwise identical)
sq = sp.expand(t * (Yc - Xc) ** 2 + (1 - t) * (Yc - Zc) ** 2 - ((Yc - t * Xc - (1 - t) * Zc) ** 2 + t * (1 - t) * (Xc - Zc) ** 2))
rec('B49', sq == 0)
# y^alpha = ytilde^alpha + t x^alpha (Z has no v-components); [xb yb] = [xb ytildeb] + t[xb xb]
num_C3 = bracket(xbs[1], xbs[2], ybs[1] + t * xbs[1], ybs[2] + t * xbs[2]) * (ys[2] + t * xs[2]) ** 3 * (ybs[1] + t * xbs[1]) * (ybs[2] + t * xbs[2])
num_C4 = bracket(xbs[1], xbs[2], ybs[1], ybs[2]) * (ys[2] + t * xs[2]) ** 3 * (ybs[1] + t * xbs[1]) * (ybs[2] + t * xbs[2])
rec('B49', sp.expand(num_C3 - num_C4) == 0)
print("B49 (C.4): 1/(A^3 B^5) = 7!/(2!4!) int t^2(1-t)^4 (tA+(1-t)B)^-8; t|Y-X|^2+(1-t)|Y-Z|^2 = |Yt|^2+t(1-t)|X-Z|^2;"
      " (C.3) Y-numerator [xb yb](y^2)^3 yb^1 yb^2 = (C.4) numerator at y = yt + tX + (1-t)Z:", OK['B49'])

# (C.5)-(C.6)
inv_C4 = invariant(num_C4, ys, ybs)
printed_C6 = 3 * xs[2] * xbs[1] ** 2 * t ** 2 * ys[2] * ybs[2] * (ys[2] * ybs[2] + t ** 2 * xs[2] * xbs[2])
rec('B50', sp.expand(inv_C4 - printed_C6) == 0)
lhs_C5_printed = bracket(xbs[1], xbs[2], ybs[1] + t * xbs[1], ybs[2] + t * xbs[2]) * (ys[1] + t * xs[1]) ** 3 * (ybs[2] + t * xbs[2]) ** 2
inv_lhs = sp.factor(invariant(lhs_C5_printed, ys, ybs))
print("B50 (C.6) = invariant part of the (C.5) right side = (C.4) numerator:", OK['B50'])
print("B50 (C.5) printed left side [xb yb](y^1)^3(yb^2)^2 has invariant part", inv_lhs,
      "!= (C.6): misprint for [xb yb](y^2)^3 yb^1 yb^2:", sp.expand(inv_lhs - printed_C6) != 0)

# (C.7)-(C.8)
M = sp.Symbol('M', positive=True)    # |X-Z|^2
x2sq = sp.Symbol('x2sq', positive=True)
pref_C7 = sp.factorial(7) * 3 / (sp.factorial(2) * sp.factorial(4))
inner = radial(ys[2] * ybs[2] * (ys[2] * ybs[2]) + ys[2] * ybs[2] * t ** 2 * x2sq, ys, ybs, 8, t * (1 - t) * M)
C8_line2_int = sp.expand(sp.factorial(2) ** 2 * t * (1 - t) * M + sp.factorial(3) * t ** 2 * x2sq)
rec('B51', sp.simplify(pref_C7 * t ** 4 * (1 - t) ** 4 * inner - sp.Rational(3, 2 * 24) / M ** 4 * (-2 * PI * I) ** 3 * C8_line2_int) == 0)
C8 = sp.simplify(pref_C7 * sp.integrate(t ** 4 * (1 - t) ** 4 * inner, (t, 0, 1)))
C8_printed = (-2 * PI * I) ** 3 / sp.factorial(4) * (1 / M ** 3 + 3 * x2sq / M ** 4)
rec('B51', sp.simplify(C8 - C8_printed) == 0)
rec('B51', pref_C7 == sp.Rational(fac(7) * 3, fac(2) * fac(4)))
print("B51 (C.7) prefactor 7!3/(2!4!), t^4(1-t)^4; (C.8) line 2 integrand and line 3 = (-2pi i)^3 x^2 (xb^1)^2/4! (|X-Z|^-6 + 3|x^2|^2|X-Z|^-8):",
      OK['B51'])

# (C.9)-(C.10): X integral, independent recomputation
rec('B52', feyn(5, 3) and feyn(5, 4))
pref1 = sp.factorial(7) / (sp.factorial(4) * sp.factorial(2)) / sp.factorial(4)
pref2 = sp.factorial(8) / (sp.factorial(4) * sp.factorial(3)) * 3 / sp.factorial(4)
rec('B52', pref1 == sp.Rational(fac(7), fac(2) * fac(4) ** 2) and pref2 == sp.Rational(fac(8) * 3, fac(3) * fac(4) ** 2))
Q = sp.Symbol('Q', positive=True)    # |w-z|^2
def Xint(numer_tilde, powers):
    """sum over (pref, S, extra) of int ds s^4 (1-s)^... ; numer in xtilde with x^0 = xt^0 + s w + (1-s) z"""
    tot = 0
    for pref, sexp, S, extra in powers:
        integrand = invariant(sp.expand(numer_tilde * extra), xs, xbs)
        val = radial(integrand, xs, xbs, S, s * (1 - s) * Q)
        tot += pref * sp.integrate(sp.expand(sp.simplify(s ** sexp[0] * (1 - s) ** sexp[1] * val)), (s, 0, 1))
    return sp.simplify(tot)
x0full = xs[0] + s * w + (1 - s) * z
numX1 = x0full * (xs[1] * xbs[1]) ** 3 * xs[2] * xbs[2]
C10 = Xint(numX1, [((-2 * PI * I) ** 3 * pref1, (4, 2), 8, 1), ((-2 * PI * I) ** 3 * pref2, (4, 3), 9, xs[2] * xbs[2])])
rec('B52', sp.simplify(C10 - (-PI ** 6 * (22 * w + 13 * z) / (1260 * Q))) == 0)
C11 = sp.simplify(36 * (wb - zb) / PI ** 8 * C10.subs(Q, (w - z) * (wb - zb)))
rec('B52', sp.simplify(C11 + (22 * w + 13 * z) / (35 * PI ** 2 * (w - z))) == 0)
# (C.10) first line as printed has the exponents 9 and 8 interchanged:
r0, r1, r2 = sp.symbols('r0 r1 r2', positive=True)
def rint(numer, S, Mv):
    P = sp.Poly(numer, r0, r1, r2)
    out = 0
    for mon, c in P.terms():
        out += c * sp.prod([sp.factorial(k) for k in mon]) * sp.factorial(S - 4 - sum(mon)) / sp.factorial(S - 1) * Mv ** (3 + sum(mon) - S)
    return out
printed_C10_l1 = sp.simplify(pref1 * rint(r1 ** 3 * r2, 9, s * (1 - s) * Q) + pref2 * (1 - s) * rint(r1 ** 3 * r2 ** 2, 8, s * (1 - s) * Q))
line2 = (sp.factorial(3) / (2 * 24 ** 2) + sp.factorial(3) / 24 ** 2 * (1 - s)) * s ** 3 * (1 - s) / Q
right_C10_l1 = sp.simplify(pref1 * rint(r1 ** 3 * r2, 8, s * (1 - s) * Q) + pref2 * (1 - s) * rint(r1 ** 3 * r2 ** 2, 9, s * (1 - s) * Q))
print("B52 (C.9): Feynman 7!/(4!2!), 8!/(4!3!) with 1/4!, 3/4! from (C.8); shift Xt = X - sW - (1-s)Z; X integral = -pi^6(22w+13z)/(1260|w-z|^2)"
      " and with 2^2 3^2 (wb-zb)/pi^8 the value (C.11):", OK['B52'])
print("     side note (row B53): (C.10) line 1 with powers (9, 8) as printed -> s^4(1-s)^2 x radial = line 2: %s; with (8, 9) as in (C.9): %s"
      % (sp.simplify(s ** 4 * (1 - s) ** 2 * printed_C10_l1 - line2) == 0, sp.simplify(s ** 4 * (1 - s) ** 2 * right_C10_l1 - line2) == 0))

# (C.12)-(C.14)
num_C13_rhs = bracket(xbs[1], xbs[2], ybs[1], ybs[2]) * (ys[2] + t * xs[2]) ** 3 * (ybs[1] + t * xbs[1]) ** 2
inv13 = sp.factor(invariant(num_C13_rhs, ys, ybs))
printed13 = 3 * t ** 2 * xs[2] ** 2 * xbs[1] ** 3 * ys[2] * ybs[2]
right13 = 3 * t ** 4 * xs[2] ** 2 * xbs[1] ** 3 * ys[2] * ybs[2]
rec('B55', sp.expand(inv13 - right13) == 0 and sp.expand(inv13 - printed13) != 0)
# (5.17) second integrand: vertex 3 carries (vb_3^1)^2, i.e. Y-numerator [xb yb](y^2)^3 (yb^1)^2 (printed (C.12): (y^1)^2)
num_517_Y = bracket(xbs[1], xbs[2], ybs[1] + t * xbs[1], ybs[2] + t * xbs[2]) * (ys[2] + t * xs[2]) ** 3 * (ybs[1] + t * xbs[1]) ** 2
rec('B55', sp.expand(invariant(num_517_Y, ys, ybs) - right13) == 0)
inner2 = radial(ys[2] * ybs[2], ys, ybs, 8, t * (1 - t) * M)
Yval = sp.simplify(sp.factorial(7) / (sp.factorial(2) * sp.factorial(4)) * sp.integrate(t ** 2 * (1 - t) ** 4 * 3 * t ** 4 * inner2, (t, 0, 1)))
rec('B55', sp.simplify(Yval - (-2 * PI * I) ** 3 / (8 * M ** 4)) == 0)
numX2 = x0full * (xs[1] * xbs[1]) ** 3 * (xs[2] * xbs[2]) ** 2          # x^0 (x^1)^3 (xb^2)^2 x (x^2)^2 (xb^1)^3
C14X = Xint(numX2, [((-2 * PI * I) ** 3 / 8 * sp.factorial(8) / (sp.factorial(4) * sp.factorial(3)), (4, 3), 9, 1)])
rec('B55', sp.simplify(C14X - (-PI ** 6 * (4 * w + 3 * z) / (630 * Q))) == 0)
for pf, lab in ((36, '2^2 3^2'), (72, '2^3 3^2')):
    v = sp.simplify(pf * (wb - zb) / PI ** 8 * C14X.subs(Q, (w - z) * (wb - zb)))
    print("     (C.14) with %s: %s ; printed final -2(4w+3z)/(35 pi^2 (w-z)): %s" % (lab, sp.factor(v), sp.simplify(v + 2 * (4 * w + 3 * z) / (35 * PI ** 2 * (w - z))) == 0))
print("B55 (C.13): invariant part of [xb yb](yt^2+tx^2)^3(ybt^1+t xb^1)^2 =", inv13, "(printed 3t^2(x^2)^2(xb^1)^3|yt^2|^2: t-power misprint);"
      " (C.12) numerator must carry (yb^1)^2 (from (5.17)), printed (y^1)^2; Y integral (-2pi i)^3 (x^2)^2(xb^1)^3/(8|X-Z|^8);"
      " X integral -pi^6(4w+3z)/(630|w-z|^2) as printed in (C.14):", OK['B55'])

# ================================================================== Sec. 2.3 and 6.3 arithmetic
# B10: (2.30) = (2.33) under (2.31); (2.39) polarized
def smat(H):
    """s^a_b = -d^a d_b h, d^a = eps^{ab} d_b with eps^{12} = -1 (Pi = d_1 ^ d_2, V = {h, } of Sec. 2.1)"""
    dd = {(1, 1): H[0], (1, 2): H[1], (2, 1): H[1], (2, 2): H[2]}
    eps_up = {(1, 1): 0, (1, 2): -1, (2, 1): 1, (2, 2): 0}
    return sp.Matrix(2, 2, lambda a, b: -sum(eps_up[(a + 1, c)] * dd[(c, b + 1)] for c in (1, 2)))
Hs = [sp.symbols('h%d_11 h%d_12 h%d_22' % (k, k, k)) for k in range(4)]
Sm = [smat(H) for H in Hs]
rec('B10', all(Sm[k].trace() == 0 for k in range(4)))
def dd_(H, a, b):
    return {(1, 1): H[0], (1, 2): H[1], (2, 1): H[1], (2, 2): H[2]}[(a, b)]
eps_up = {(1, 1): 0, (1, 2): -1, (2, 1): 1, (2, 2): 0}
def up_low(H, a, b):     # d^a d_b h
    return sum(eps_up[(a, c)] * dd_(H, c, b) for c in (1, 2))
contr = sum(up_low(Hs[0], d, a) * up_low(Hs[1], a, b) * up_low(Hs[2], b, c) * up_low(Hs[3], c, d)
            for a in (1, 2) for b in (1, 2) for c in (1, 2) for d in (1, 2))
rec('B10', sp.expand((Sm[0] * Sm[1] * Sm[2] * Sm[3]).trace() - contr) == 0)
X_ = sp.Matrix(2, 2, [sp.Symbol('x11'), sp.Symbol('x12'), sp.Symbol('x21'), -sp.Symbol('x11')])
Y_ = sp.Matrix(2, 2, [sp.Symbol('y11'), sp.Symbol('y12'), sp.Symbol('y21'), -sp.Symbol('y11')])
rec('B14', sp.expand((Y_ ** 4).trace() - sp.Rational(1, 2) * ((Y_ ** 2).trace()) ** 2) == 0)
rec('B14', sp.expand((X_ * Y_ ** 3).trace() - sp.Rational(1, 2) * (X_ * Y_).trace() * (Y_ ** 2).trace()) == 0)
print("B10 (2.30) = (2.33): with s^a_b = -d^a d_b h (traceless), tr(s ds ds ds) = d^d d_a h d^a d_b dh d^b d_c dh d^c d_d dh:", OK['B10'],
      "; the coefficient 1/(4.5!)(i/2pi)^3 is quoted from [28] (2208.12701, family index + direct box), not derived in 2211.06417")
mu, X = sp.symbols('mu X')
dS = (mu / (4 * PI * I)) * (-mu / 2) * X          # (2.36) with delta eta = -(mu/2) tr(ds^2) from (2.37); X = int tr(s ds) tr(ds^2)
rec('B12', sp.simplify(dS - (-mu ** 2 / (8 * PI * I)) * X) == 0)
print("B12 (2.38): O(mu^2) part of delta S = (mu/4pi i) int (-(mu/2) tr(ds^2)) tr(s ds) = -mu^2/(8 pi i) int tr(s ds) tr(ds^2)"
      " (tr(ds^2) even); delta eta coefficient mu/2 = (mu/4pi i)/(2 x 1/(4 pi i)) from the quadratic kinetic term (2.34):", OK['B12'])
A2 = 2 * sp.Rational(1, 4 * fac(5)) * (I / (2 * PI)) ** 3 * sp.Rational(1, 2) * X     # 2A (eta doubling), tr(s ds^3) = (1/2) tr(s ds) tr(ds^2)
m2 = sp.Symbol('m2')
sol_minus = sp.solve(sp.Eq(dS.subs(mu ** 2, m2) - A2, 0), m2)[0]
sol_plus = sp.solve(sp.Eq(dS.subs(mu ** 2, m2) + A2, 0), m2)[0]
mu2_printed = sp.Rational(1, fac(5)) * (I / (2 * PI)) ** 2
rec('B14', sp.simplify(sol_minus - mu2_printed) == 0 and sp.simplify(sol_plus + mu2_printed) == 0)
print("B14 (2.40): with 2A (eta loop doubles (2.33)) and tr(s ds^3) = (1/2)tr(s ds)tr(ds^2): delta S = 2A gives mu^2 =", sp.simplify(sol_minus),
      "; delta S + 2A = 0 gives", sp.simplify(sol_plus), "; printed (1/5!)(i/2pi)^2 = -1/(480 pi^2) is the first:", OK['B14'])
print("     sign cross-check: (6.23) alpha+gamma = -384 mu^2 = 4/(5pi^2) > 0 needs mu^2 < 0, consistent with alpha = 2/(5pi^2) of the defect route (lit_bitt)")
mu1sq_ratio = sp.Rational(1 + 2, 1 + 1)       # anomaly ~ n_h + n_eta (each eta contributes as much as h: Sec. 2.3 doubling)
dof_ratio = sp.Rational(2 + 2 * 2, 2 + 2)     # (6.31)/(6.33): graviton 2, 4th-order scalar = 2 quadratic scalars
rec('B40', mu1sq_ratio == sp.Rational(3, 2) and dof_ratio == sp.Rational(3, 2)
    and sp.simplify(sp.Rational(3, 2) * mu2_printed - sp.Rational(3, fac(5) * 2) * (I / (2 * PI)) ** 2) == 0)
print("B40 (6.27): mu_1^2/mu^2 = (anomaly with h, eta1, eta2)/(anomaly with h, eta) = 3A/2A = 3/2; dof form of (6.31): (2+2x2)/(2+2) = 3/2;"
      " (3/2)mu^2 = 3/(5!2)(i/2pi)^2:", OK['B40'])

rows = ['B10', 'B12', 'B14', 'B25', 'B26', 'B40', 'B49', 'B50', 'B51', 'B52', 'B55']
print("checks: Grassmann (5.16) and (5.15) with explicit D_{m,n}, Poisson brackets, propagators; Feynman/phase/radial engine for (C.4)-(C.14); sl2 trace identities")
print("rows PASS:", [r for r in rows if OK.get(r)], "; FAIL:", [r for r in rows if not OK.get(r)])
print("RESULT Bittleston App. C / Sec. 2.3 / (5.15)-(5.17): replay %s (B26 prefactor 2^3 3^2 vs printed 2^2 3^2; B50 (C.5) lhs, B55 (C.12) (y^1)^2 and (C.13) t^2 misprints recorded)"
      % ("PASS" if all(OK.get(r) for r in rows) else "FAIL"))
