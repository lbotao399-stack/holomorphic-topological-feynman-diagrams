#!/usr/bin/env python3
"""Operatope 2207.14321: propagators (2)-(18), (129)-(146); KCL/KVL (27),(32),(34),(63); weights (§2.8, §4.5);
sliding-graph counts (Fig. 4); segment/bisegment (55),(56),(59)-(61); triangle chain (66)-(70);
z-dependent relations (76),(77),(81),(83),(84),(89)-(91),(101),(106),(107); omega_tri (152); fn18.

Conventions.
  I_G = I^{S1}_G = (-1)^{n(n+1)/2} K_htk (code/htk/CONVENTIONS.md), edges in lexicographic order, root = last label.
  z-dependence: sp_reduce(G).taylor(lam, z, N) = [K_0..K_N], K_m homogeneous of degree m in z.
  Numeric rational lam, z; every z scaled by s; identities checked coefficientwise in s to order N (exact).
  Forms: dict {sorted tuple of basis indices: sympy coefficient}; holomorphic x treated as a parameter
  (the forms carry only dxbar, dx^R, dt), so dbar = sum dxbar^j d/dxbar^j.
"""
import sys, os, itertools, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("REPO_ROOT", os.path.normpath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(REPO, 'code'))
from fractions import Fraction as F
from math import factorial
import sympy as sp
from htk import Graph, sp_reduce

CHK = {}

# ------------------------------------------------------------------ exterior algebra
def fwedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            seq = list(ka) + list(kb)
            sgn = (-1)**sum(1 for i in range(len(seq)) for j in range(i+1, len(seq)) if seq[i] > seq[j])
            k = tuple(sorted(seq))
            out[k] = out.get(k, 0) + sgn*va*vb
    return out

def fadd(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return out

def fscale(c, f):
    return {k: c*v for k, v in f.items()}

def fzero(f):
    return all(sp.simplify(v) == 0 for v in f.values())

def fd(f, pairs):
    """sum_j d(basis_j) wedge d/d(var_j) f, pairs = [(var, basis index)]."""
    out = {}
    for var, b in pairs:
        out = fadd(out, fwedge({(b,): 1}, {k: sp.diff(v, var) for k, v in f.items()}))
    return out

def fcontract(f, vec):
    """i_V f, vec = {basis index: component}."""
    out = {}
    for k, v in f.items():
        for pos, b in enumerate(k):
            if b in vec:
                kk = k[:pos] + k[pos+1:]
                out[kk] = out.get(kk, 0) + (-1)**pos*vec[b]*v
    return out

def fsimp(f):
    return {k: sp.simplify(v) for k, v in f.items() if sp.simplify(v) != 0}

# ------------------------------------------------------------------ part A: 4d propagator (2)-(18)
print("part A: 4d propagator, basis 0=dt, 1=dxbar1, 2=dxbar2")
t, eps, r = sp.symbols('t epsilon r', positive=True)
x1, x2, xb1, xb2 = sp.symbols('x1 x2 xb1 xb2')
DT, DB1, DB2 = 0, 1, 2
K = t**-2*sp.exp(-(x1*xb1 + x2*xb2)/t)
dbar = lambda f: fd(f, [(xb1, DB1), (xb2, DB2)])
dt_ = lambda f: fd(f, [(t, DT)])
dbar_star = lambda g: {(DB1,): sp.diff(g, x2), (DB2,): -sp.diff(g, x1)}
Lap = lambda g: sp.diff(g, x1, xb1) + sp.diff(g, x2, xb2)
w6 = {(DB1,): xb2*K/t, (DB2,): -xb1*K/t}                       # integrand of (6)
w10 = dbar_star(K)                                              # integrand of (10)
CHK['10=-6'] = fzero(fadd(w10, w6))
print("  (9)-(10): dbar* K_t = -(1/t)(xb2 dxb1 - xb1 dxb2) K_t, i.e. integrand(10) = -integrand(6):", CHK['10=-6'])
CHK['(8)'] = sp.simplify(Lap(K) - sp.diff(K, t)) == 0
CHK['dbardbar*'] = fzero(fadd(dbar(w10), {(DB1, DB2): Lap(K)}))
print("  (8) Delta K_t = d_t K_t:", CHK['(8)'], "; dbar dbar* K_t = -Delta K_t d^2xb:", CHK['dbardbar*'])
# dbar P_eps = int_eps^inf dbar(w) dt, with Delta K_t = d_t K_t; t-integral in r = |x|
Kr = t**-2*sp.exp(-r**2/t)
CHK['dbar w6'] = fzero(fadd(dbar(w6), {(DB1, DB2): -sp.diff(K, t)}))
tint = sp.simplify(sp.integrate(sp.diff(Kr, t), (t, eps, sp.oo)))
CHK['(11)'] = CHK['dbardbar*'] and CHK['(8)'] and sp.simplify(-tint - Kr.subs(t, eps)) == 0
CHK['(6)->-K'] = CHK['dbar w6'] and sp.simplify(tint + Kr.subs(t, eps)) == 0
P2 = sp.integrate(t**-3*sp.exp(-r**2/t), (t, 0, sp.oo))
CHK['(6)eps0=(2)'] = sp.simplify(P2 - r**-4) == 0
norm = sp.integrate(t**-2*sp.exp(-r**2/t)*2*sp.pi**2*r**3, (r, 0, sp.oo))
CHK['intK'] = sp.simplify(norm - sp.pi**2) == 0
print("  (6) at eps=0: int_0^inf t^-3 e^{-r^2/t} dt = %s, so P(6)|_{eps=0} = (2): %s; int K_t d^4x = %s"
      % (P2, CHK['(6)eps0=(2)'], sp.simplify(norm)))
print("  => dbar P = -pi^2 d^2xb delta^4(x) for P of (2) (K_eps -> pi^2 delta^4); printed (3): +pi^2")
CHK['(3)wrong'] = CHK['(6)->-K'] and CHK['(6)eps0=(2)'] and CHK['intK']
# (12): d^2xb ^ d^2x in the complex orientation du1 dv1 du2 dv2
u1, v1, u2, v2 = range(4)
dxb = [{(u1,): 1, (v1,): -sp.I}, {(u2,): 1, (v2,): -sp.I}]
dx = [{(u1,): 1, (v1,): sp.I}, {(u2,): 1, (v2,): sp.I}]
vol = fwedge(fwedge(dxb[0], dxb[1]), fwedge(dx[0], dx[1]))
c12 = sp.simplify(vol.get((0, 1, 2, 3), 0))
val12 = sp.simplify(c12*sp.pi**2/(2*sp.pi*sp.I)**2)
CHK['(12)'] = (c12 == 4 and val12 == -1)
print("  (12): d^2xb d^2x = %s d^4x (orientation du1 dv1 du2 dv2); int K_t d^2xb d^2x/(2 pi i)^2 = %s;"
      " = +1 iff d^2xb d^2x = -4 d^4x" % (c12, val12))
calP = fadd(fwedge({(DT,): 1/t}, {(DB1,): xb2*K, (DB2,): -xb1*K}), {(DB1, DB2): K})      # (13)
CHK['(15)'] = fzero(fadd(dt_(calP), dbar(calP)))
CHK['(16)'] = fzero(fcontract(calP, {DT: t, DB1: xb1, DB2: xb2}))
y1, y2 = xb1/t, xb2/t
dy = lambda yy: fd({(): yy}, [(t, DT), (xb1, DB1), (xb2, DB2)])
P17 = fscale(sp.exp(-(y1*x1 + y2*x2)), fwedge(dy(y1), dy(y2)))
CHK['(17)'] = fzero(fadd(P17, fscale(-1, calP)))
print("  (15) (d_t+dbar)P = 0:", CHK['(15)'], "; (16) i_{t d_t + xb.d_xb} P = 0:", CHK['(16)'],
      "; (17) P = e^{-y.x} d^2y, y = xb/t:", CHK['(17)'])

# ------------------------------------------------------------------ part B: 2d, 3d, (T,H) propagators
print("part B: (129)-(146)")
X1, X2 = sp.symbols('X1 X2', real=True)
D1, D2 = 1, 2
dd2 = lambda f: fadd(fd(f, [(t, DT)]), fd(f, [(X1, D1), (X2, D2)]))
s1, s2 = X1/sp.sqrt(t), X2/sp.sqrt(t)
ds = lambda s_: fd({(): s_}, [(t, DT), (X1, D1), (X2, D2)])
P130 = fscale(sp.exp(-(s1**2 + s2**2))/sp.pi, fwedge(ds(s1), ds(s2)))
E2 = sp.exp(-(X1**2 + X2**2)/t)
P131 = fadd({(D1, D2): E2/(sp.pi*t)}, fwedge({(DT,): -E2/(2*sp.pi*t**2)}, {(D2,): X1, (D1,): -X2}))
CHK['(130)=(131)'] = fzero(fadd(P130, fscale(-1, P131)))
CHK['2d closed'] = fzero(dd2(P131))
R2 = X1**2 + X2**2
I132 = sp.simplify(sp.integrate(t**-2*sp.exp(-r**2/t), (t, eps, sp.oo)))
CHK['(132)'] = sp.simplify(I132 - (1 - sp.exp(-r**2/eps))/r**2) == 0
reg = {(D2,): (1 - sp.exp(-R2/eps))*X1/(2*sp.pi*R2), (D1,): -(1 - sp.exp(-R2/eps))*X2/(2*sp.pi*R2)}
src = fd(reg, [(X1, D1), (X2, D2)])
CHK['(133)'] = sp.simplify(src[(D1, D2)] - sp.exp(-R2/eps)/(sp.pi*eps)) == 0
rr = sp.symbols('rr', positive=True)
CHK['(134)'] = sp.simplify(sp.integrate(sp.exp(-rr**2)*rr, (rr, 0, sp.oo))/sp.pi - 1/(2*sp.pi)) == 0
print("  (130) = (131):", CHK['(130)=(131)'], "; (d_t+d)P^2d = 0:", CHK['2d closed'], "; (132) t-integral:",
      CHK['(132)'], "; (133) source d(132) = (pi eps)^-1 e^{-|x|^2/eps} d^2x:", CHK['(133)'],
      "; (134) radial integral = 1/(2 pi):", CHK['(134)'])
# 3d: basis 0=dt, 1=dxbC, 2=dxR; xC holomorphic parameter
xC, xbC, xR = sp.symbols('xC xbC xR')
E3 = sp.exp(-(xR**2 + xC*xbC)/t)
d3 = lambda f: fadd(fd(f, [(t, DT)]), fd(f, [(xbC, 1), (xR, 2)]))
yv, sv = xbC/t, xR/sp.sqrt(t)
P139 = fscale(sp.exp(-sv**2 - xC*yv)/sp.sqrt(sp.pi),
              fwedge(fd({(): yv}, [(t, DT), (xbC, 1), (xR, 2)]), fd({(): sv}, [(t, DT), (xbC, 1), (xR, 2)])))
def P140(c):
    return fadd({(1, 2): E3/sp.sqrt(sp.pi*t**3)}, fwedge({(DT,): -c*t**sp.Rational(-5, 2)*E3}, {(2,): xbC, (1,): -xR/2}))
CHK['139 closed'] = fzero(d3(P139))
CHK['140 printed = 139'] = fzero(fadd(P140(1/(2*sp.sqrt(sp.pi))), fscale(-1, P139)))
CHK['140 c=1/sqrtpi = 139'] = fzero(fadd(P140(1/sp.sqrt(sp.pi)), fscale(-1, P139)))
CHK['140 printed closed'] = fzero(d3(P140(1/(2*sp.sqrt(sp.pi)))))
I142 = sp.simplify(sp.integrate(t**sp.Rational(-5, 2)*sp.exp(-r**2/t), (t, 0, sp.oo)))
print("  (139) closed under d_t+d':", CHK['139 closed'], "; (140) printed (dt-term coefficient 1/(2 sqrt pi)) = (139):",
      CHK['140 printed = 139'], "; with 1/sqrt(pi): ", CHK['140 c=1/sqrtpi = 139'], "; printed (140) closed:",
      CHK['140 printed closed'])
print("  int_0^inf t^-5/2 e^{-r^2/t} dt = %s: printed (141) -> (142) coefficient 1/4 (consistent with printed (140));"
      " from (139) the coefficient is 1/2" % I142)
CHK['(142)'] = sp.simplify(I142/(2*sp.sqrt(sp.pi)) - 1/(4*r**3)) == 0
Rsq = xR**2 + xC*xbC
regc = lambda c: {(2,): c*xbC*sp.integrate(t**sp.Rational(-5, 2)*sp.exp(-rr/t), (t, eps, sp.oo)).subs(rr, Rsq),
                  (1,): -c*xR/2*sp.integrate(t**sp.Rational(-5, 2)*sp.exp(-rr/t), (t, eps, sp.oo)).subs(rr, Rsq)}
src3 = lambda c: sp.simplify(fd(regc(c), [(xbC, 1), (xR, 2)]).get((1, 2), 0) - sp.exp(-Rsq/eps)/sp.sqrt(sp.pi*eps**3))
CHK['(143) c=1/sqrtpi'] = src3(1/sp.sqrt(sp.pi)) == 0
CHK['(143) printed'] = src3(1/(2*sp.sqrt(sp.pi))) == 0
print("  d' of the regularised propagator = (143): with 1/sqrt(pi): %s; with printed 1/(2 sqrt pi): %s"
      % (CHK['(143) c=1/sqrtpi'], CHK['(143) printed']))
ss = sp.symbols('ss', real=True)
CHK['(146)norm'] = all(sp.simplify(sp.integrate(sp.exp(-ss**2), (ss, -sp.oo, sp.oo))**T/sp.pi**sp.Rational(T, 2) - 1) == 0
                       for T in (1, 2, 3))
print("  (146): pi^{-T/2} int e^{-s^2} d^Ts = 1 for T=1,2,3:", CHK['(146)norm'], "; (H,T)=(2,0),(1,1),(0,2) closedness",
      "= (15)/(17), (139), (130):", CHK['(15)'] and CHK['139 closed'] and CHK['2d closed'])
CHK['fn18'] = all(1*V == 0*E + 2 for V in (2,) for E in range(1, 8))
print("  fn18: (H+T)|V| = (H+T-1)|E| + H+T+1 at H+T=1 gives |V| = 2 for every |E|:", CHK['fn18'])

# ------------------------------------------------------------------ part C: KCL/KVL, (32), (34), (63)
print("part C: currents")
xs = {v: sp.Symbol('xb%d' % v) for v in range(1, 6)}
ts = {}
def yE(e):
    ts.setdefault(e, sp.Symbol('t%d%d' % e, positive=True))
    return (xs[e[0]] - xs[e[1]])/ts[e]
TT = ([1, 2, 3, 4, 5], [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)])
lamv = {v: sp.Symbol('lam%d' % v) for v in range(1, 6)}
xh = {v: sp.Symbol('x%d' % v) for v in range(1, 6)}
yy = {e: sp.Symbol('y%d%d' % e) for e in TT[1]}
expo = sum(lamv[v]*xh[v] for v in TT[0]) - sum(yy[e]*(xh[e[0]] - xh[e[1]]) for e in TT[1])
CHK['(32)'] = all(sp.expand(sp.diff(expo, xh[v]) - (lamv[v] - sum(yy[e] for e in TT[1] if e[0] == v)
                                                     + sum(yy[e] for e in TT[1] if e[1] == v))) == 0 for v in TT[0])
cycles = [[((1, 3), 1), ((3, 5), 1), ((1, 5), -1)], [((3, 4), 1), ((4, 5), 1), ((3, 5), -1)],
          [((2, 4), 1), ((4, 5), 1), ((2, 5), -1)], [((1, 3), 1), ((3, 4), 1), ((2, 4), -1), ((2, 5), 1), ((1, 5), -1)]]
CHK['(34)'] = all(sp.simplify(sum(sg*ts.setdefault(e, sp.Symbol('t%d%d' % e, positive=True))*yE(e)
                                  for e, sg in c)) == 0 for c in cycles)
CHK['(63)'] = sp.simplify(yE((1, 3)) - (ts[(1, 3)]**-1)*(ts.setdefault((1, 2), sp.Symbol('t12', positive=True))*yE((1, 2))
                                                         + ts.setdefault((2, 3), sp.Symbol('t23', positive=True))*yE((2, 3)))) == 0
print("  (27),(32): x_v-derivative of sum lam.x - sum y_e.(x_e0 - x_e1) = lam_v - sum_{e(0)=v} y + sum_{e(1)=v} y:",
      CHK['(32)'], "; (34) sum_{e in loop} t_e y_e = 0 on 4 tritriangle cycles:", CHK['(34)'],
      "; (63) y13 = (t12/t13) y12 + (t23/t13) y23:", CHK['(63)'])

# ------------------------------------------------------------------ part D: htk z-series
def to_F(v):
    if isinstance(v, F):
        return v
    if isinstance(v, int):
        return F(v)
    v = sp.sympify(v)
    if not v.is_Rational:
        v = sp.nsimplify(sp.simplify(v))
    return F(int(v.p), int(v.q))

def S1(n):
    return (-1)**(n*(n+1)//2)

_red = {}
def Iser(G, lam, z, N):
    """s-series [c_0..c_N] of I^{S1}_G(lam; s z); lam: dict label -> vector (root implied), z: dict edge -> vector."""
    labels, edges = G
    key = (tuple(labels), tuple(edges))
    if key not in _red:
        idx = {v: i for i, v in enumerate(labels)}
        _red[key] = sp_reduce(Graph(len(labels), [(idx[a], idx[b]) for a, b in edges]), D=2)
    lam_l = [[lam[v][0], lam[v][1]] for v in labels[:-1]]
    z_l = [list(z.get(e, (F(0), F(0)))) for e in edges]
    Ks = _red[key].taylor(lam_l, z_l, N)
    n = len(edges) - len(labels) + 1
    return [S1(n)*to_F(k) for k in Ks]

def expser(c, N):
    return [c**m/factorial(m) for m in range(N + 1)]

def mul(a, b):
    N = len(a) - 1
    return [sum(a[i]*b[m - i] for i in range(m + 1)) for m in range(N + 1)]

def add(*ss_):
    return [sum(c) for c in zip(*ss_)]

def neg(a):
    return [-c for c in a]

def V(*c):
    return tuple(F(x) for x in c)

def vadd(*vs):
    return tuple(sum(c) for c in zip(*vs))

def vneg(a):
    return tuple(-c for c in a)

def dot(a, b):
    return a[0]*b[0] + a[1]*b[1]

def zero(sr):
    return all(c == 0 for c in sr)

def first_nz(sr):
    for m, c in enumerate(sr):
        if c != 0:
            return "O(s^%d) coefficient %s" % (m, c)
    return "0"

rng = random.Random(220714321)
rv = lambda: (F(rng.randint(-9, 9), rng.randint(1, 4)), F(rng.randint(-9, 9), rng.randint(1, 4)))
SEG = ([1, 2], [(1, 2)])
TRI = ([1, 2, 3], [(1, 2), (1, 3), (2, 3)])
BI = ([1, 2, 3, 4], [(1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])
NT, NB, NTT = 5, 4, 3
print("part D: z-series by htk Taylor (orders: segment/triangle %d, bitriangle %d, tritriangle %d)" % (NT, NB, NTT))

# segment (55),(56)
ok = True
for _ in range(3):
    l1, z12 = rv(), rv()
    I = Iser(SEG, {1: l1}, {(1, 2): z12}, NT)
    ok &= I == expser(-dot(l1, z12), NT) and I == expser(dot(vneg(l1), z12), NT)
CHK['(55)(56)'] = ok
print("  (55),(56): I_seg = e^{-lam1.z12} = e^{lam2.z12} (lam2 = -lam1):", ok)

# bisegment (59)-(61): e^{(lam3 - d_z23).z13} e^{-lam2.z23} = e^{-lam2.z23} e^{(lam2+lam3).z13}
a2, a3, Z13, Z23 = [sp.Matrix(sp.symbols('%s1 %s2' % (n, n))) for n in ('l2', 'l3', 'w', 'u')]
s_ = sp.Symbol('s')
f0 = sp.exp(-s_*(a2.dot(Z23)))
lhs, term = 0, f0
for k in range(7):
    lhs += term/sp.factorial(k)
    term = -(Z13[0]*sp.diff(term, Z23[0]) + Z13[1]*sp.diff(term, Z23[1]))       # z13.d_z23 is s-neutral
lhs = sp.series(sp.exp(s_*a3.dot(Z13))*lhs, s_, 0, 7).removeO()
rhs = sp.series(sp.exp(-s_*a2.dot(Z23) + s_*(a2 + a3).dot(Z13)), s_, 0, 7).removeO()
CHK['(59)-(61)'] = sp.expand(lhs - rhs) == 0
print("  (59)-(61) bisegment relation, symbolic to O(s^6):", CHK['(59)-(61)'])

# weights §2.8 / §4.5
def weight_ok(G, w, N):
    labels, edges = G
    lam = {v: rv() for v in labels[:-1]}
    z = {e: rv() for e in edges}
    A = Iser(G, lam, z, N)
    B = Iser(G, {v: (2*a[0], 2*a[1]) for v, a in lam.items()}, {e: (3*a[0], 3*a[1]) for e, a in z.items()}, N)
    return all(B[m] == F(2)**(w + m)*F(3)**m*A[m] for m in range(N + 1))
TTG = ([1, 2, 3, 4, 5], [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)])
CHK['weights'] = weight_ok(TRI, 2, NT) and weight_ok(BI, 4, NB) and weight_ok(TTG, 6, 2)
print("  §2.8 weight 2|E|-2|V|+2 (lam +1, z -1): K_m(2 lam, 3 z) = 2^{w+m} 3^m K_m(lam, z) for triangle w=2,"
      " bitriangle w=4, tritriangle w=6:", CHK['weights'])

# triangle chain (66)-(70) vs htk
a, b = sp.symbols('a b')          # a = lam3.Z, b = lam2.Z, lam1.Z = -a-b
t12, t13 = sp.symbols('t12 t13', positive=True)
I68 = sp.integrate(sp.integrate(sp.exp(t13*a - t12*b), (t13, 0, 1 - t12)), (t12, 0, 1))
I69 = sp.integrate((sp.exp(a + t12*(-a - b)) - sp.exp(-t12*b))/a, (t12, 0, 1))
I70 = ((sp.exp(-b) - sp.exp(a))/(-a - b) + (sp.exp(-b) - 1)/b)/a
pts = [(sp.Rational(3, 7), sp.Rational(-5, 4)), (sp.Rational(2, 3), sp.Rational(1, 5))]
CHK['(68)=(69)=(70)'] = all(abs(sp.N((I68 - I69).subs({a: p, b: q}), 30)) < 1e-25 and
                            abs(sp.N((I68 - I70).subs({a: p, b: q}), 30)) < 1e-25 for p, q in pts)
# series of (67)/(70) vs htk triangle with reference vertex 1 (paper) -> labels [2,3,1], root 1
ok = True
for _ in range(2):
    l2, l3, z12, z13, z23 = rv(), rv(), rv(), rv(), rv()
    Zv = vadd(z12, z23, vneg(z13))
    sa, sb = dot(l3, Zv), dot(l2, Zv)
    ser = sp.series(I70.subs({a: s_*sp.Rational(sa.numerator, sa.denominator),
                              b: s_*sp.Rational(sb.numerator, sb.denominator)}), s_, 0, NT + 1).removeO()
    wedge23 = l2[0]*l3[1] - l2[1]*l3[0]
    pre = expser(dot(l2, z12) + dot(l3, z13), NT)
    p70 = mul(pre, [wedge23*to_F(ser.coeff(s_, m)) for m in range(NT + 1)])
    # htk: labels [2,3,1], root 1; edges (2,3) z23, (2,1) = -z12, (3,1) = -z13 (orientation reversal flips z)
    G = ([2, 3, 1], [(2, 3), (2, 1), (3, 1)])
    Ih = Iser(G, {2: l2, 3: l3}, {(2, 3): z23, (2, 1): vneg(z12), (3, 1): vneg(z13)}, NT)
    # edge order (23),(21),(31) vs paper lexicographic (12),(13),(23): permutation sign
    perm = [2, 0, 1]
    sg = (-1)**sum(1 for i in range(3) for j in range(i+1, 3) if perm[i] > perm[j])
    ok &= [sg*c for c in Ih] == p70
CHK['(66)-(70) vs htk'] = ok
print("  (68) = (69) = (70) (closed forms, 30 digits at 2 points):", CHK['(68)=(69)=(70)'],
      "; (66)/(70) series = I^{S1}_tri (reference vertex 1, lexicographic edges) to O(s^%d):" % NT, ok)

def ftri(l1, l2, Z, N=NT):
    return Iser(TRI, {1: l1, 2: l2}, {(1, 2): Z}, N)

ok76, ok77 = True, True
for _ in range(3):
    l1, l2, Z = rv(), rv(), rv()
    f = ftri(l1, l2, Z)
    ok76 &= ftri(l2, l1, vneg(Z)) == neg(f)
    l12 = vneg(vadd(l1, l2))
    ok77 &= mul(expser(dot(l2, Z), NT), ftri(l2, l12, Z)) == f and mul(expser(-dot(l1, Z), NT), ftri(l12, l1, Z)) == f
CHK['(76)'], CHK['(77)'] = ok76, ok77
print("  (74): f_tri[l1,l2;Z] = I^{S1}_tri(l; z12=Z, z13=z23=0);  (76):", ok76, "; (77) both equalities:", ok77)

# (81), (83), (84) on the square
def Itri(l1, l2, zA, zB, zC, N=NT):
    return Iser(TRI, {1: l1, 2: l2}, {(1, 2): zA, (1, 3): zB, (2, 3): zC}, N)
r81, r83p, r83c, r84p, r84c = True, True, True, True, True
for _ in range(3):
    L1, L2, L3 = rv(), rv(), rv()
    L4 = vneg(vadd(L1, L2, L3))
    z12, z13, z24, z34 = rv(), rv(), rv(), rv()
    T1 = mul(expser(-dot(L1, z12), NT), Itri(vadd(L1, L2), L3, vadd(z13, vneg(z12)), z24, z34))
    T2 = mul(expser(-dot(L2, z24), NT), Itri(L1, vadd(L2, L4), vadd(z12, z24), z13, vneg(z34)))
    T3 = mul(expser(-dot(L1, z13), NT), Itri(vadd(L1, L3), L2, vadd(z12, vneg(z13)), z34, z24))
    T4 = neg(mul(expser(-dot(L3, z34), NT), Itri(L1, L2, z12, vadd(z13, z34), z24)))
    r81 &= zero(add(T1, T2, T3, T4))
    Z = vadd(z13, z34, vneg(z24), vneg(z12))
    eZ = expser(dot(L1, Z), NT)
    A = lambda sg: ftri(vadd(L1, L2), L3, sg)
    B = lambda sg: ftri(L1, vneg(vadd(L1, L3)), sg)
    C = lambda sg: ftri(vadd(L1, L3), L2, sg)
    D = lambda sg: ftri(L1, L2, sg)
    mZ = vneg(Z)
    p83 = add(mul(eZ, A(mZ)), B(Z), C(Z), neg(D(Z)))
    c83 = add(mul(eZ, A(Z)), B(mZ), C(mZ), neg(D(mZ)))
    p84 = add(mul(eZ, A(Z)), B(mZ), C(Z), neg(D(mZ)))
    r83p &= zero(p83); r83c &= zero(c83); r84p &= zero(p84)
    if _ == 0:
        nz83, nz84 = first_nz(p83), first_nz(p84)
CHK['(81)'], CHK['(83)printed_fails'], CHK['(83)corrected'], CHK['(84)printed_fails'] = r81, not r83p, r83c, not r84p
print("  (81) four shifted triangles sum to 0:", r81)
print("  (83) printed (divided by the common exponential; Z=z13+z34-z24-z12): holds %s (first nonzero %s);"
      " with Z -> -Z in all four f: holds %s" % (r83p, nz83, r83c))
print("  (84) printed: holds %s (first nonzero %s); with the third term f[l1+l3,l2;-Z] (= corrected (83)): %s"
      % (r84p, nz84, r83c))

# bitriangle (89)-(91)
def Ibi(lam, z, N=NB):
    return Iser(BI, lam, z, N)
def fbi(l1, l2, l3, Z1, Z2, N=NB):
    return Ibi({1: l1, 2: l2, 3: l3}, {(3, 4): Z1, (2, 4): Z2}, N)
r89, r90, r91 = True, True, True
for _ in range(2):
    l1, l2, l3 = rv(), rv(), rv()
    l4 = vneg(vadd(l1, l2, l3))
    z = {e: rv() for e in BI[1]}
    Z1 = vadd(z[(1, 3)], z[(3, 4)], vneg(z[(1, 4)]))
    Z2 = vadd(z[(1, 3)], vneg(z[(2, 3)]), z[(2, 4)], vneg(z[(1, 4)]))
    pre = -dot(l1, z[(1, 4)]) + dot(l2, vadd(z[(1, 3)], vneg(z[(1, 4)]), vneg(z[(2, 3)]))) \
        + dot(l3, vadd(z[(1, 3)], vneg(z[(1, 4)])))
    f = fbi(l1, l2, l3, Z1, Z2)
    r89 &= Ibi({1: l1, 2: l2, 3: l3}, z) == mul(expser(pre, NB), f)
    r90 &= f == mul(expser(dot(l4, Z2), NB), fbi(l2, l1, l3, vadd(Z1, vneg(Z2)), vneg(Z2)))
    r91 &= f == mul(expser(-dot(l2, Z2), NB), fbi(l1, l2, l4, vneg(Z1), vneg(Z2)))
CHK['(89)'], CHK['(90)'], CHK['(91)'] = r89, r90, r91
print("  (88),(89): I_bi = e^{-l1.z14 + l2.(z13-z14-z23) + l3.(z13-z14)} f_bi[l;Z1,Z2], f_bi = I(z34=Z1, z24=Z2):", r89,
      "; (90):", r90, "; (91):", r91)

# (101) six-term z=0 identity
Ls = {i: sp.symbols('p%d q%d' % (i, i)) for i in range(1, 5)}
W = lambda u, v: u[0]*v[1] - u[1]*v[0]
lc = lambda *pairs: tuple(sum(c*Ls[i][k] for c, i in pairs) for k in (0, 1))
f96 = lambda A_, B_, C_: sp.Rational(1, 24)*W(A_, tuple(B_[k] + 2*C_[k] for k in (0, 1)))*W(B_, tuple(A_[k] + 2*C_[k] for k in (0, 1)))
P101 = sum(sg*sp.Rational(1, 24)*W(lc(*p1), lc(*p2))*W(lc(*p3), lc(*p4)) for sg, p1, p2, p3, p4 in [
    (1, [(1, 1)], [(1, 2), (2, 3), (2, 4)], [(1, 2)], [(1, 1), (2, 3), (2, 4)]),
    (-1, [(1, 1)], [(1, 2), (-2, 2), (-2, 4)], [(1, 2)], [(1, 1), (-2, 1), (-2, 4)]),
    (1, [(1, 1)], [(1, 3), (2, 2), (2, 4)], [(1, 3)], [(1, 1), (2, 2), (2, 4)]),
    (-1, [(1, 1)], [(1, 3), (-2, 3), (-2, 4)], [(1, 3)], [(1, 1), (-2, 1), (-2, 4)]),
    (1, [(1, 2)], [(1, 3), (2, 1), (2, 4)], [(1, 3)], [(1, 2), (2, 1), (2, 4)]),
    (-1, [(1, 2)], [(1, 3), (-2, 3), (-2, 4)], [(1, 3)], [(1, 2), (-2, 2), (-2, 4)])])
from100 = (f96(lc((1, 1)), lc((1, 2)), lc((1, 3), (1, 4))) - f96(lc((1, 1)), lc((1, 2)), lc((-1, 1), (-1, 2), (-1, 4)))
           + f96(lc((1, 1)), lc((1, 3)), lc((1, 2), (1, 4))) - f96(lc((1, 1)), lc((1, 3)), lc((-1, 1), (-1, 3), (-1, 4)))
           + f96(lc((1, 2)), lc((1, 3)), lc((1, 1), (1, 4))) - f96(lc((1, 2)), lc((1, 3)), lc((-1, 2), (-1, 3), (-1, 4))))
CHK['(101)'] = sp.expand(P101) == 0 and sp.expand(P101 - from100) == 0
print("  (101) printed six-term sum = 0 identically and = (100) at Z=0 with (96):", CHK['(101)'])

# tritriangle (106), (107)
def Itt(lam, z, N=NTT):
    return Iser(TTG, lam, z, N)
def ftt(l1, l2, l3, l4, W1, W2, W3, N=NTT):
    return Itt({1: l1, 2: l2, 3: l3, 4: l4}, {(4, 5): W1, (3, 5): W2, (2, 4): W3}, N)
r106, r107p, r107m = True, True, True
for _ in range(2):
    l = {v: rv() for v in (1, 2, 3, 4)}
    z = {e: rv() for e in TTG[1]}
    W1 = vadd(z[(1, 3)], z[(3, 4)], z[(4, 5)], vneg(z[(1, 5)]))
    W2 = vadd(z[(1, 3)], z[(3, 5)], vneg(z[(1, 5)]))
    W3 = vadd(z[(1, 5)], vneg(z[(2, 5)]), z[(2, 4)], vneg(z[(3, 4)]), vneg(z[(1, 3)]))
    dl = {1: z[(1, 5)], 2: z[(2, 5)], 3: vadd(z[(1, 5)], vneg(z[(1, 3)])),
          4: vadd(vneg(z[(1, 3)]), z[(1, 5)], vneg(z[(3, 4)]))}
    f = ftt(l[1], l[2], l[3], l[4], W1, W2, W3)
    r106 &= Itt(l, z) == mul(expser(-sum(dot(l[v], dl[v]) for v in dl), NTT), f)
    rhs = mul(expser(dot(vadd(l[3], l[4]), W3), NTT), ftt(l[2], l[1], l[4], l[3], vadd(W2, W3), vadd(W1, W3), vneg(W3)))
    r107p &= f == rhs
    r107m &= f == neg(rhs)
    if _ == 0:
        nz107 = first_nz(add(f, neg(rhs)))
perm = [3, 4, 1, 2, 5, 7, 6]
inv = sum(1 for i in range(7) for j in range(i+1, 7) if perm[i] > perm[j])
CHK['(106)'], CHK['(107)printed_fails'], CHK['(107)minus'] = r106, not r107p, r107m
print("  (103)-(106) with delta_v as printed, f = I(z45=W1, z35=W2, z24=W3, others 0):", r106)
print("  (107) printed (Z3 read as W3): holds %s (first nonzero %s); with an overall minus sign: %s;"
      " edge permutation of 1<->2,3<->4 in lexicographic order: %d inversions" % (r107p, nz107, r107m, inv))

# (152) omega_tri vs htk
ok152 = True
T1_, T2_, T3_ = sp.symbols('T1 T2 T3', nonnegative=True)
def simplex_int(poly):
    P = sp.Poly(sp.expand(poly), T1_, T2_, T3_)
    return sum(c*sp.factorial(i)*sp.factorial(j)*sp.factorial(k)/sp.factorial(i + j + k + 2) for (i, j, k), c in P.terms())
for _ in range(2):
    l1, l2, zz1, zz2, zz3 = rv(), rv(), rv(), rv(), rv()
    R = lambda q: sp.Rational(q.numerator, q.denominator)
    dotS = lambda u, v: R(u[0])*v[0] + R(u[1])*v[1]
    zv1, zv2, zv3 = [(R(q[0]), R(q[1])) for q in (zz1, zz2, zz3)]
    Ev = dotS(l1, [T1_*(zv2[k] + zv3[k]) + (T2_ + T3_)*zv1[k] for k in (0, 1)]) + \
        dotS(l2, [(T1_ + T3_)*zv2[k] + T2_*(zv1[k] - zv3[k]) for k in (0, 1)])
    w12 = R(l1[0]*l2[1] - l1[1]*l2[0])
    om = [to_F(-w12*simplex_int((-Ev)**m/sp.factorial(m))) for m in range(NT + 1)]
    Ih = Iser(TRI, {1: l1, 2: l2}, {(1, 2): zz3, (1, 3): zz1, (2, 3): zz2}, NT)
    ok152 &= om == neg(Ih)
CHK['(152)'] = ok152
print("  (151),(152): int_{t1+t2+t3=1} omega_tri (orientation dt2 dt3, Dirichlet moments) = -I^{S1}_tri"
      " (edges e1=(1,3), e2=(2,3), e3=(1,2)) to O(s^%d):" % NT, ok152)

# ------------------------------------------------------------------ part E: sliding graphs (Fig. 4)
def canon(n, edges):
    best = None
    for p in itertools.permutations(range(n)):
        c = tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in edges))
        if best is None or c < best:
            best = c
    return best
def connected(n, edges):
    seen, st = {0}, [0]
    while st:
        u = st.pop()
        for a, b in edges:
            for p, q in ((a, b), (b, a)):
                if p == u and q not in seen:
                    seen.add(q); st.append(q)
    return len(seen) == n
counts = {}
for n in (3, 4, 5):
    allE = list(itertools.combinations(range(n), 2))
    cls = set()
    for es in itertools.combinations(allE, 2*n - 4):
        if not connected(n, es):
            continue
        if all(2*k >= sum(1 for e in es if e[0] in S and e[1] in S) + 3
               for k in range(2, n) for S in itertools.combinations(range(n), k)):
            cls.add(canon(n, es))
    counts[n] = len(cls)
CHK['Fig4'] = (counts == {3: 1, 4: 2, 5: 5})
print("part E: connected sliding graphs (39) up to isomorphism at |V| = 3,4,5:", [counts[n] for n in (3, 4, 5)],
      "(printed 1,2,5; total %d)" % sum(counts.values()))

print("checks:", " ".join("%s=%s" % (k, v) for k, v in CHK.items()))
expect_false = {'140 printed = 139', '140 printed closed', '(143) printed'}
ok = all((not v) if k in expect_false else v for k, v in CHK.items())
print("RESULT Operatope 2207.14321: (8)-(11), (13), (15)-(17), (27),(32),(34),(55),(56),(59)-(61),(63),(66)-(70),(76),(77),(81),"
      "(89)-(91),(101),(106),(130)-(134),(139),(146),(152), weights, Fig. 4 counts reproduced; (10) = -(6); (3) has -pi^2;"
      " (12) = -1 in the complex orientation; (83), (84), (107) fail as printed (corrected forms hold);"
      " (140)-(142) dt-term coefficient 1/(2 sqrt pi) inconsistent with (139) (needs 1/sqrt pi, propagator 1/2): %s"
      % ("PASS" if ok else "FAIL"))
