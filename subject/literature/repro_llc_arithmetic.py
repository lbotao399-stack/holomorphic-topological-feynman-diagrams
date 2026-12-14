#!/usr/bin/env python3
"""Heat-kernel normalizations and arithmetic of LLC 2611.24160 (sources/LLC_main.tex).

Model of the spinor conventions (eq-sum-spinor-conventions): x^{+.+} = w1, x^{+.-} = w2 holomorphic; |x|_E^2 = x^-_a x^{+a}
(eq-C-heat-spatial vs eq-C-explicit-propagator at z = 0) forces x^-_{.+} = wb1, x^-_{.-} = wb2, and with
x^-_a = eps_{ab} x^{-b}, eps_{+-} = -1: x^{-.+} = wb2, x^{-.-} = -wb1.  d^4x_c = du1 dv1 du2 dv2 (w = u + i v).
"""
import sys
sys.dont_write_bytecode = True
import itertools
import sympy as sp

CHK = {}

def ext(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            seq = list(ka) + list(kb)
            sg = (-1)**sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            k = tuple(sorted(seq))
            out[k] = out.get(k, 0) + sg*va*vb
    return out
def add(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + cb*v
    return out
def scal(c, a):
    return {k: c*v for k, v in a.items()}
def dform(a, coords):
    """exterior derivative; coords = [(symbol, basis index)]"""
    out = {}
    for k, v in a.items():
        for s, i in coords:
            out = add(out, ext({(i,): sp.diff(v, s)}, {k: 1}))
    return out
def iszero(a):
    return all(sp.simplify(v) == 0 for v in a.values())

# ---- (1) orientation: Omega ^ dx^{-.+} ^ dx^{-.-} in real coordinates (0,1,2,3) = (u1,v1,u2,v2)
dw = [{(0,): 1, (1,): sp.I}, {(2,): 1, (3,): sp.I}]
dwb = [{(0,): 1, (1,): -sp.I}, {(2,): 1, (3,): -sp.I}]
Omega = scal(2, ext(dw[0], dw[1]))
dxm_p, dxm_m = dwb[1], scal(-1, dwb[0])
top = ext(ext(Omega, dxm_p), dxm_m)
c_top = sp.simplify(top.get((0, 1, 2, 3), 0))
CHK['orient'] = c_top == 8
print("(1) Omega ^ dx^{-.+} ^ dx^{-.-} = %s d^4x_c; b-00919 (= -8 d^4x_E) <=> d^4x_E = -d^4x_c" % c_top)

# ---- (2) eq-C-heat-spatial: int_{C^2} Omega ^ [K_t] = 1 (d^4x_E positive); ball flux and eq-ring-propagator-residue
t, eps, r, rho, a = sp.symbols('t epsilon r rho a', positive=True)
coefK = -1/(32*sp.pi**2*t**2)                      # [K_t] = coefK e^{-|x|^2/2t} dx^{-.+} dx^{-.-}
dens_E = coefK*c_top*(-1)                          # Omega^[K_t] = dens_E e^{-|x|^2/2t} d^4x_E
tot = sp.simplify(dens_E*2*sp.pi**2*sp.integrate(rho**3*sp.exp(-rho**2/(2*t)), (rho, 0, sp.oo)))
CHK['A66'] = tot == 1
ball = sp.simplify((dens_E*2*sp.pi**2*sp.integrate(rho**3*sp.exp(-rho**2/(2*t)), (rho, 0, r))).subs(t, eps))
flux_claim = 1 - (1 + r**2/(2*eps))*sp.exp(-r**2/(2*eps))
CHK['B26 flux'] = sp.simplify(ball - flux_claim) == 0 and sp.limit(flux_claim, eps, 0, '+') == 1
tint = sp.integrate(t**-3*sp.exp(-a/(2*t)), (t, 0, sp.oo))
CHK['B26 P'] = sp.simplify(tint - 4/a**2) == 0 and sp.simplify(-tint/(32*sp.pi**2) + 1/(8*sp.pi**2*a**2)) == 0
print("(2) eq-C-heat-spatial: int Omega ^ [K_t] = %s: %s ; eq-ring-propagator-residue: int_{|x|<=r} Omega ^ [K_eps] ="
      " 1 - (1 + r^2/2eps) e^{-r^2/2eps} -> 1: %s ; int_0^inf dt t^-3 e^{-a/2t} = %s, so eq-C-explicit-propagator at"
      " (eps,L,z) = (0,inf,0) gives -x^-dx^-/(8 pi^2 |x|^4): %s" % (tot, CHK['A66'], CHK['B26 flux'], tint, CHK['B26 P']))

# ---- (3) forms in (t, wb1, wb2): basis 0 = dt, 1 = dwb1, 2 = dwb2; w1, w2 parameters
w1, w2, wb1, wb2 = sp.symbols('w1 w2 wb1 wb2')
R2 = w1*wb1 + w2*wb2
E = sp.exp(-R2/(2*t))
xm_dxm = {(2,): wb1, (1,): -wb2}                   # x^-_a dx^{-a} = wb1 dwb2 - wb2 dwb1
dxp_dxm = ext({(2,): 1}, {(1,): -1})               # dx^{-.+} ^ dx^{-.-} = dwb2 ^ (-dwb1)
K = scal(coefK*E, dxp_dxm)
dbarstarK = scal(-E/(32*sp.pi**2*t**3), xm_dxm)    # integrand of eq-C-explicit-propagator at z = 0
dbar = lambda f: dform(f, [(wb1, 1), (wb2, 2)])
lhs = dbar(dbarstarK)
rhs = {k: -sp.diff(v, t) for k, v in K.items()}
CHK['A73'] = iszero(add(lhs, rhs, -1))
y1, y2 = wb1/(2*t), wb2/(2*t)                       # y_{+.+}, y_{+.-} (eq-1-8)
coords3 = [(t, 0), (wb1, 1), (wb2, 2)]
d2y = ext(dform({(): y1}, coords3), dform({(): y2}, coords3))
lhsJ = add(K, ext({(0,): 1}, dbarstarK), -1)
rhsJ = scal(-E/(8*sp.pi**2), d2y)
CHK['A74'] = iszero(add(lhsJ, rhsJ, -1)) and sp.simplify(y1*w1 + y2*w2 - R2/(2*t)) == 0
CHK['A81'] = iszero(ext(scal(sp.Function('f')(t, wb1, wb2), xm_dxm), scal(sp.Function('g')(t, wb1, wb2), xm_dxm)))
print("(3) eq-C-explicit-propagator integrand = dbar^*K_t: dbar(integrand) = -d_t [K_t], so dbar P_{eps,L} = K_eps - K_L"
      " (z = 0): %s ; eq-C-current-Jacobian: [K] - dt ^ [dbar^*K] = -(8 pi^2)^-1 e^{-y_a x^{+a}} d^2y, y = x^-/(2t): %s ;"
      " eq-1-13: any two propagators on one pair of vertices are multiples of x^-_a dx^{-a}, wedge = 0: %s"
      % (CHK['A73'], CHK['A74'], CHK['A81']))

# ---- (4) prefactors
okA75 = okA76 = okB72 = True
for n in range(0, 13):
    okA75 &= sp.simplify((-1)**n*(-8*sp.pi**2)**n*(-1/(8*sp.pi**2))**(2*n + 1) + 1/(8*sp.pi**2)**(n + 1)) == 0
    okA76 &= sp.simplify(-(-8*sp.pi**2)**(n + 1)/(8*sp.pi**2)**(n + 1) - (-1)**n) == 0
    lhs72 = sp.Rational(1, 2)*sp.I**(n + 1)*(-8*sp.pi**2)**(-n)*sp.Rational(1, 4)**n/(sp.factorial(n)**3*(n + 1))
    okB72 &= sp.simplify(lhs72 - (-1)**n*sp.I**(n + 1)/(2*(32*sp.pi**2)**n*sp.factorial(n)**3*(n + 1))) == 0
okA76 &= sp.simplify(2*(2*sp.pi*sp.I)**2 + 8*sp.pi**2) == 0
CHK['A75'], CHK['A76'], CHK['B72'] = okA75, okA76, okB72
print("(4) (-1)^n(-8pi^2)^n(-1/8pi^2)^{2n+1} = -1/(8pi^2)^{n+1}: %s ; 2(2pi i)^2 = -8pi^2 and -(-8pi^2)^{n+1}/(8pi^2)^{n+1}"
      " = (-1)^n: %s ; (1/2) i^{n+1}(-8pi^2)^{-n} 4^{-n}/((n!)^3(n+1)) = (-1)^n i^{n+1}/(2(32pi^2)^n(n!)^3(n+1)) (eq-Qnzero): %s"
      "   (n = 0..12)" % (okA75, okA76, okB72))

# ---- (5) counting arithmetic
n, ell, m, rr = sp.symbols('n ell m r', integer=True)
V, I = n + 2, 2*n + 1
CHK['A82'] = sp.expand(I - (2*V - 3)) == 0 and sp.expand(I - V + 1 - n) == 0
CHK['B18'] = sp.expand((2*n + 3) - (2*(n + 3) - 3)) == 0 and sp.expand((2*n + 3) - (n + 3) + 1 - (n + 1)) == 0
CHK['B117'] = sp.expand((I - 1 + 2) - 2*(V - 1)) == 0
CHK['B28'] = sp.simplify(sp.Symbol('hbar')**(2*n + 1)/(sp.Symbol('hbar')*sp.factorial(n)*sp.Symbol('hbar')**n)
                         - sp.Symbol('hbar')**n/sp.factorial(n)) == 0
CHK['B83'] = sp.expand(3*n - (n + 1) - (2*n - 1)) == 0 and all(2*k - 1 > 0 and 2*(k + 1) > 3 for k in range(1, 50))
CHK['B97'] = sp.expand(ell*rr + (m + 1) - (ell - 1)*rr - (rr + m + 1)) == 0
r1, r2, r3, r4 = sp.symbols('r1:5')
CHK['B50'] = sp.expand((1 - r3 - r4)**2 - (1 - r3 - r4)*(1 - r1 - r4) + (1 - r3 - r4)*(r3 - r2) - (r1 - r2)*(1 - r3 - r4)) == 0
print("(5) |V| = n+2, |I| = 2n+1: |I| = 2|V|-3, loops n: %s ; ternary |V| = n+3, |I| = 2n+3 = 2|V|-3, loops n+1: %s ;"
      " |I|-1+2 = 2(|V|-1): %s ; hbar^{2n+1}/(hbar n! hbar^n) = hbar^n/n!: %s ; 3n-(n+1) = 2n-1 > 0, 2(n+1) > 3 (n >= 1): %s ;"
      " l r + (m+1) - (l-1) r = r+m+1: %s ; l.3815 polynomial identity: %s"
      % (CHK['A82'], CHK['B18'], CHK['B117'], CHK['B28'], CHK['B83'], CHK['B97'], CHK['B50']))

# ---- (6) resistance-map Jacobians
T = sp.Symbol('T', positive=True)
tvu_ = (1 - r1)*T/(1 - r2); tvw_ = r1*T/(1 - r2); tuw_ = T/r2
J = sp.Matrix([[sp.diff(tvu_/tuw_, v) for v in (r1, r2)], [sp.diff(tvw_/tuw_, v) for v in (r1, r2)]]).det()
CHK['A103'] = sp.simplify(J + r2/(1 - r2)**3) == 0
print("(6) l.2479 footnote: d(t_vu/t_uw) ^ d(t_vw/t_uw) = %s dr1 ^ dr2 (printed -r2/(1-r2)^3): %s" % (sp.factor(J), CHK['A103']))
tvu, tvw, tvx, tux = sp.symbols('t_vu t_vw t_vx t_ux', positive=True)
twx = 1
S = tvu*tvw + tvu*tvx + tvw*tvx
Tuw = S/tvx
Tux = 1/(1/tux + tvw/S)
Twx = 1/(sp.Integer(1)/twx + tvu/S)
R1, R2_ = Tux/tux, Twx/twx
F = [R1, R2_, Tuw/Twx, Tux/Twx]
JM = sp.Matrix([[sp.diff(f, v) for v in (tvu, tvw, tvx, tux)] for f in F])
def claim(tu, tx):
    return -R2_**3*tu*tx**2/(R1**2*((1 - R1)*(1 - R2_)*tu + (1 - R2_)*tx + (1 - R1))**3)
pts = [dict(zip((tvu, tvw, tvx, tux), p)) for p in [(sp.Rational(2, 3), sp.Rational(5, 7), sp.Rational(3, 2), sp.Rational(4, 5)),
                                                    (3, sp.Rational(1, 4), 2, sp.Rational(7, 3)), (1, 2, 3, 5),
                                                    (sp.Rational(1, 9), 4, sp.Rational(2, 7), sp.Rational(11, 3))]]
Jv = [sp.cancel(JM.subs(p).det()) for p in pts]      # exact rational determinants at rational points
readA = all(sp.cancel(j - claim(Tuw/Twx, Tux/Twx).subs(p)) == 0 for j, p in zip(Jv, pts))
readB = all(sp.cancel(j - claim(Tuw, Tux).subs(p)) == 0 for j, p in zip(Jv, pts))
invA = all(sp.cancel(1/j - claim(Tuw/Twx, Tux/Twx).subs(p)) == 0 for j, p in zip(Jv, pts))
neg = all(j < 0 for j in Jv)
CHK['B47 printed'] = not readA and not readB
CHK['B47 inverse'] = invA and neg
print("(6') l.3742 star-triangle + two parallel merges, t_wx = 1, map (t_vu,t_vw,t_vx,t_ux) -> (r1, r2, t_uw^red/t_wx^red,"
      " t_ux^red/t_wx^red): det = printed formula with t^red the ratio coordinates: %s, with absolute t^red: %s ;"
      " 1/det = printed formula (ratio coordinates), i.e. the printed formula is the determinant of the inverse map: %s ;"
      " det < 0: %s (exact, 4 rational points)" % (readA, readB, invA, neg))

# ---- (7) eq-2-40: hbar^{k-2}{I^k}/k! at k = n+2 equals hbar^n Q_n I/(n+2) with Q_n I = {I^{n+2}}/(n+1)!
CHK['B4'] = all(sp.Rational(1, sp.factorial(k + 2)) == sp.Rational(1, k + 2)/sp.factorial(k + 1) for k in range(0, 20))
print("(7) eq-2-40: 1/(n+2)! = (1/(n+2)) (1/(n+1)!), n = 0..19:", CHK['B4'])

# ---- (8) charge tuples (eq-E-charges via code/holography/charges.py) in tab-census-overview, local-ch9-su-classes,
#          local-ch9-sosp-classes; l.4865; l.592
import os, re
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'code'))
from holography.charges import llc_charges
TEX = open(os.path.join(HERE, '..', '..', 'sources', 'LLC_main.tex')).read().split('\n')
pat = re.compile(r'\((\d+),(\d+),(\d+);(\d+),(\d+)\)_\{?(\d+)\}?\$?(?:\\textsuperscript\{[a-z]\})?(?:,|\\newline)\s*\$\(([^$]*)\)\$')
def num(tok):
    tok = tok.strip()
    m = re.fullmatch(r'\\tfrac(\{\d+\}|\d)(\{\d+\}|\d)', tok)
    if m:
        return Fraction(int(m.group(1).strip('{}')), int(m.group(2).strip('{}')))
    return Fraction(int(tok))
found, bad = [], []
for a, b, name in [(446, 496, 'tab-census-overview'), (528, 564, 'local-ch9-su-classes'), (569, 594, 'local-ch9-sosp-classes')]:
    for m in pat.finditer('\n'.join(TEX[a - 1:b])):
        th = tuple(int(m.group(i)) for i in (1, 2, 3)); npm = (int(m.group(4)), int(m.group(5))); Y = int(m.group(6))
        E_, Rs, jj = m.group(7).split(';')
        pr = (num(E_), tuple(num(x) for x in Rs.split(',')), tuple(num(x) for x in jj.split(',')))
        E, R, JL, JR = llc_charges(th, npm, Y)
        found.append((th, npm, Y))
        if (E, tuple(R), (JL, JR)) != pr:
            bad.append((name, th, npm, Y, pr, (E, R, JL, JR)))
CHK['A20'] = len(found) > 0 and not bad
E, R, JL, JR = llc_charges((4, 4, 4), (0, 0), 7)
CHK['B108'] = (E, R, JL, 2*(E + JL)) == (Fraction(19, 2), (Fraction(3, 2),)*3, Fraction(5, 2), 24)
okA28 = True
for N in (3, 4, 5):
    E, R, JL, JR = llc_charges((2*N - 3, 3, 3), (0, 0), 2*N + 2)
    okA28 &= E == Fraction(4*N + 5, 2) and JL == Fraction(1, 2)
CHK['A28'] = okA28
print("(8) eq-E-charges on the printed (theta;n+,n-)_Y -> (E;R_I;J_L,J_R) tuples of the three tables: %d tuples (%d distinct"
      " sectors), mismatches %s ; l.4865 (4,4,4;0,0)_7: E = 19/2, R_I = 3/2, J_L = 5/2, 2(E+J_L) = 24: %s ;"
      " l.592 (2N-3,3,3;0,0)_{2N+2}: E = (4N+5)/2, J_L = 1/2, N = 3,4,5: %s" % (len(found), len(set(found)), bad,
                                                                               CHK['B108'], CHK['A28']))

# ---- (9) eq-1-24 (C.1): spanning-tree average of tree currents = Kirchhoff solution (KCL with sources, KVL t_e y_e = dphi)
def spanning_trees(nv, edges):
    for comb in itertools.combinations(range(len(edges)), nv - 1):
        par = list(range(nv))
        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        ok = True
        for i in comb:
            a_, b_ = f(edges[i][0]), f(edges[i][1])
            if a_ == b_:
                ok = False
                break
            par[a_] = b_
        if ok:
            yield set(comb)
def tree_current(nv, edges, T, e, lam):
    adj = {v: [] for v in range(nv)}
    for i in T:
        if i != e:
            u, v = edges[i]; adj[u].append(v); adj[v].append(u)
    seen, st = {edges[e][0]}, [edges[e][0]]
    while st:
        u = st.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v); st.append(v)
    return sum(lam[v] for v in seen)
okC1 = True
graphs = {'bitriangle': (4, [(0, 1), (1, 2), (2, 0), (1, 3), (3, 2)]), 'K4': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
          'tritriangle': (5, [(0, 1), (1, 2), (2, 0), (1, 3), (3, 2), (3, 4), (4, 2)])}
for gname, (nv, edges) in graphs.items():
    tt = [sp.Rational(k + 2, 2*k + 3) for k in range(len(edges))]
    lam = [sp.Rational(k*k - 3, k + 1) for k in range(nv - 1)]
    lam.append(-sum(lam))
    Ts = list(spanning_trees(nv, edges))
    w = [sp.Mul(*[tt[h] for h in range(len(edges)) if h not in T]) for T in Ts]
    yC1 = [sum(wi*(tree_current(nv, edges, T, e, lam) if e in T else 0) for wi, T in zip(w, Ts))/sum(w) for e in range(len(edges))]
    ph = sp.symbols('ph0:%d' % nv)
    yK = [(ph[u] - ph[v])/tt[i] for i, (u, v) in enumerate(edges)]           # t_e y_e = phi(e(0)) - phi(e(1))
    eqs = [sum(yK[i] for i, (u, v) in enumerate(edges) if u == x) - sum(yK[i] for i, (u, v) in enumerate(edges) if v == x) - lam[x]
           for x in range(nv - 1)] + [ph[nv - 1]]
    sol = sp.solve(eqs, ph, dict=True)[0]
    okC1 &= all(sp.simplify(yC1[i] - yK[i].subs(sol)) == 0 for i in range(len(edges)))
CHK['B113'] = okC1
print("(9) eq-1-24 (C.1): spanning-tree-weighted tree currents = solution of KCL (sources lambda) and KVL (t_e y_e = potential"
      " drop) on bitriangle, K4, tritriangle at rational t, lambda:", okC1)

print("checks:", " ".join("%s=%s" % (k, v) for k, v in CHK.items()))
ok = all(CHK.values())
print("RESULT LLC eq-C-heat-spatial, eq-ring-propagator-residue, eq-C-explicit-propagator (z=0), eq-C-current-Jacobian, eq-1-13,"
      " l.1956 and l.1971 constants, l.2479 Jacobian, counting identities, eq-2-40, charge tuples, eq-1-24; l.3742 printed Jacobian is that of the inverse map (sign holds): %s" % ("PASS" if ok else "FAIL"))
