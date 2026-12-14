#!/usr/bin/env python3
"""GKW 2403.13049: (64), (74)-(83), (86)-(101), (111)/(112), (154), (164), (169)-(171), (177), (180), (196)-(198),
(240)-(243); tree normalization via BG (lit_bgt).

Conventions.
  H=1 integrals (89)/(98): I_N(lam; z) = oint_{|w|=1} dw/(2 pi i) e^{lam w} / prod_e (w + z_e) (|z_e| small);
  contour integrals by the trapezoidal rule on circles (spectrally accurate), compared with residue sums.
  H=2 integrals: I^{S1} = (-1)^{n(n+1)/2} K_htk (code/htk/CONVENTIONS.md), root = last label.
  Exponent convention fixed by Operatope (152), replayed in repro_operatope_z.log line 30:
  omega ~ e^{-lam.A^{-1}(B^T T^{-1} z)}, B_{ev} = delta_{v,e(0)} - delta_{v,e(1)}, T = diag(t_e), A = B^T T^{-1} B.
"""
import sys, os, itertools, random, cmath
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("REPO_ROOT", os.path.normpath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(REPO, 'code'))
from fractions import Fraction as F
import sympy as sp
import mpmath as mp
from htk import Graph, sp_reduce

mp.mp.dps = 30
CHK = {}

# ------------------------------------------------------------------ (74), (82), (83), (75)-(81)
def IN(N):
    return F(2)**(1 - N) if N % 2 else F(0)
def I2(a, b):                                       # (82)
    return F((-1)**b - (-1)**a, 2**(a + b))
R = range(1, 9)
CHK['(74)'] = all((-1)**(a + b)*IN(c)*IN(a + b) - (-1)**c*IN(b)*IN(a + c) + IN(a)*IN(b + c) == 0
                  for a in R for b in R for c in R)
CHK['(82)'] = all(I2(a, b) == (-1)**b*IN(a + b) for a in range(0, 9) for b in range(0, 9) if a + b > 0) and \
    all(I2(a, 0) == IN(a) for a in R)
CHK['(83)'] = all(I2(a, 0)*I2(0, b + c) - I2(b, 0)*I2(c, a) + I2(c, 0)*I2(a + b, 0) == 0 for a in R for b in R for c in R)
print("(74) for N1,N2,N3 = 1..8 with I_N = 2^{1-N}[N odd]:", CHK['(74)'])
print("(82): I_{N12,N21} = (-1)^{N21} I_{N12+N21} (P = sign/2 is odd under reversal) for N12,N21 = 0..8:", CHK['(82)'],
      "; (83) for N12,N13,N23 = 1..8:", CHK['(83)'])

def region_sum(a, b, c, literal):
    """(79)-(81) as signed sums over sign patterns (s12,s13,s23); Delta^-_N carries (-1)^N; factors reordered to
    the edge order 12,13,23 with the Koszul sign of moving blocks of 1-forms.  Term (80): literal=True takes the
    written factor order (13)(23)(12); literal=False keeps the Gamma(S) edges in the order of Gamma, (13)(12)(23)."""
    tot = {}
    def add(p, v):
        tot[p] = tot.get(p, 0) + v
    def w(sg, N):
        return 1 if sg > 0 else (-1)**N
    for s12 in (1, -1):
        for s in (1, -1):
            # (79): [D+_12 - D-_12] x [D-_{13+23} - D+_{13+23}], order (12)(13,23)
            add((s12, s, s), (1 if s12 > 0 else -1)*w(s12, a)*(1 if s < 0 else -1)*w(s, b + c))
    for s13 in (1, -1):
        for s23 in (1, -1):
            # (80): -(-1)^{N13 N12} [D+_13 - D-_13] x [D+_23 x D-_12 - D-_23 x D+_12], order (13)(23)(12)
            s12 = -s23
            koz = (-1)**(a*(b + c)) if literal else (-1)**(a*b)
            add((s12, s13, s23), -(-1)**(b*a)*(1 if s13 > 0 else -1)*w(s13, b)*(1 if s23 > 0 else -1)*w(s23, c)*w(s12, a)*koz)
    for s23 in (1, -1):
        for s in (1, -1):
            # (81): (-1)^{N23 N12 + N23 N13} [D+_23 - D-_23] x [D+_{12+13} - D-_{12+13}], order (23)(12,13)
            koz = (-1)**(c*(a + b))
            add((s, s, s23), (-1)**(c*a + c*b)*(1 if s23 > 0 else -1)*w(s23, c)*(1 if s > 0 else -1)*w(s, a + b)*koz)
    return tot
CHK['(78)-(81)'] = all(all(v == 0 for v in region_sum(a, b, c, False).values()) for a in R for b in R for c in R)
CHK['(80)literal'] = all(all(v == 0 for v in region_sum(a, b, c, True).values()) for a in R for b in R for c in R)
oddfail = all(any(region_sum(a, b, c, True).values()) == ((a*c) % 2 == 1) for a in R for b in R for c in R)
print("(78)-(81): with the printed signs, every sign-pattern coefficient vanishes (N's = 1..8) when the Gamma(S) edges of"
      " the second term keep the order of Gamma (12 before 23):", CHK['(78)-(81)'], "; reading the written factor order"
      " (13)(23)(12) of (80) literally:", CHK['(80)literal'], "(nonzero exactly when N12*N23 is odd:", oddfail, ")")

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
ok75 = True
xr = sp.Symbol('x')
for N in range(2, 6):
    ts = sp.symbols('t1:%d' % (N + 1), positive=True)
    prod = {(): 1}
    for k in range(N):                               # basis: 0..N-1 = dt_k, N = dx
        s = xr/sp.sqrt(ts[k])
        prod = ext(prod, {(k,): sp.diff(s, ts[k]), (N,): sp.diff(s, xr)})
    rhs = {}
    for k in range(N):
        key = tuple(i for i in range(N) if i != k) + (N,)
        rhs[key] = (-1)**k*ts[k]*(xr/2)**(N - 1)/sp.Mul(*[tt**sp.Rational(3, 2) for tt in ts])
    dxpart = {kk: v for kk, v in prod.items() if N in kk}
    ok75 &= all(sp.simplify(dxpart.get(kk, 0) - rhs.get(kk, 0)) == 0 for kk in set(dxpart) | set(rhs))
    ok75 &= set(prod) - set(dxpart) == {tuple(range(N))}
CHK['(75)'] = ok75
print("(75): dx-component of prod_e ds_e (s_e = x/sqrt t_e) equals the printed form for N = 2..5; the remaining component"
      " is prop. to prod dt_e (zero on the facets t_e = eps):", ok75)

# ------------------------------------------------------------------ H=1 contour integrals (86)-(101)
def IN_res(lam, zs):
    return mp.fsum(mp.e**(-lam*z)/mp.fprod([zz - z for j, zz in enumerate(zs) if j != i]) for i, z in enumerate(zs))
def circle(f, c, r, M):
    """oint_{|w-c|=r} dw/(2 pi i) f(w) by the M-point trapezoidal rule."""
    s = 0
    for k in range(M):
        w = c + r*mp.expjpi(2*mp.mpf(k)/M)
        s += f(w)*(w - c)
    return s/M
rng = random.Random(2403)
rz = lambda n: [mp.mpf(rng.randint(-40, 40))/1000 + 1j*mp.mpf(rng.randint(-40, 40))/1000 for _ in range(n)]
ok99, ok100, ok101 = True, True, True
for N in (1, 2, 3, 4):
    zs, lam, dl = rz(N), mp.mpf(rng.randint(1, 30))/10, mp.mpf(rng.randint(-20, 20))/100
    cont = circle(lambda w: mp.e**(lam*w)/mp.fprod([w + z for z in zs]), 0, 1, 64)
    ok99 &= abs(cont - IN_res(lam, zs)) < mp.mpf(10)**-20
    ok100 &= abs(IN_res(lam, zs) - (-1)**(N - 1)*circle(lambda w: mp.e**(-lam*w)/mp.fprod([w - z for z in zs]), 0, 1, 64)) < 1e-20
    ok101 &= abs(IN_res(lam, zs) - mp.e**(lam*dl)*IN_res(lam, [z + dl for z in zs])) < 1e-20
# series form of (97): simplex integral = lam^{N-1} sum_m (-lam)^m h_m(z)/(N-1+m)!
def hm(zs, m):
    return mp.fsum(mp.fprod([zs[i] for i in c]) for c in itertools.combinations_with_replacement(range(len(zs)), m))
ok97 = True
for N in (2, 3, 4):
    zs, lam = rz(N), mp.mpf(13)/10
    ser = lam**(N - 1)*mp.fsum((-lam)**m*hm(zs, m)/mp.factorial(N - 1 + m) for m in range(0, 25))
    ok97 &= abs(ser - IN_res(lam, zs)) < 1e-20
CHK['(97)-(99)'], CHK['(100)'], CHK['(101)'] = ok99 and ok97, ok100, ok101
print("(97)-(99): contour (98)/(89) = residue sum (99) (N = 1..4, 64-point trapezoid, 1e-20) and = simplex integral (97)"
      " (Dirichlet series):", ok99 and ok97, "; (100) [I_N(-lam;-z) as the contour integral of its definition]:", ok100,
      "; (101):", ok101)

# (86)-(96): almost 1-Laman three-vertex graph; N12 edges z12, N13 edges z13, N23 edges z23
def c_list(lam, zs):
    return [(mp.e**(-lam*z)/mp.fprod([zz - z for j, zz in enumerate(zs) if j != i]), z) for i, z in enumerate(zs)]
ok86, ok94 = True, True
M = 64
for (n12, n13, n23) in [(1, 1, 1), (1, 2, 1), (2, 1, 2), (2, 2, 1), (1, 1, 2)]:
    z12, z13, z23 = rz(n12), rz(n13), rz(n23)
    l1, l2 = mp.mpf(rng.randint(5, 25))/10, mp.mpf(rng.randint(5, 25))/10
    def integrand(w1, w2):
        return mp.e**(l1*w1 + l2*w2)/(mp.fprod([w1 + z for z in z13])*mp.fprod([w2 + z for z in z23])
                                      * mp.fprod([w1 - w2 + z for z in z12]))
    A_num = circle(lambda w2: circle(lambda w1: integrand(w1, w2), w2, mp.mpf(3)/10, M), 0, 1, M)
    B_num = circle(lambda w2: circle(lambda w1: integrand(w1, w2), 0, 2, 2*M), 0, 1, M)
    C_num = circle(lambda w2: circle(lambda w1: integrand(w1, w2), 0, mp.mpf(1)/2, M), 0, 1, M)
    # residue forms
    A = mp.fsum(c*IN_res(l1 + l2, [z - g for z in z13] + z23) for c, g in c_list(l1, z12))              # (96), (88), (86)/(87)
    B = mp.fsum(c*IN_res(l1, z13 + [z + g for z in z12]) for c, g in c_list(l2, z23))                    # (94)/(91)/(92)
    C = (-1)**n12*mp.fsum(c*IN_res(l2, z23 + [-(z - g) for z in z12]) for c, g in c_list(l1, z13))      # (95)/(93)
    ok86 &= abs(A_num - A) < 1e-15 and abs(B_num - B) < 1e-15 and abs(C_num - C) < 1e-15
    ok94 &= abs(B - C - A) < 1e-15
CHK['(86)-(93)'], CHK['(94)-(96)'] = ok86, ok94
print("(86)-(93): A = oint_{|w1-w2|=0.3}, B = oint_{|w1|=2}, C = oint_{|w1|=1/2} (64x64 / 128x64 trapezoid) equal the"
      " residue forms (96), (94), (95) [(88): both sides = A]:", ok86)
print("(94)-(96): B - C - A = 0 for (N12,N13,N23) in {111,121,212,221,112}:", ok94,
      "; the printed subscripts of the first factors in (94), (95) (N13 with z23, N23 with z13) do not match their"
      " argument lists; the identity holds with the lengths of the lists as written")

# ------------------------------------------------------------------ (64) for H=1 and H=2
zz = sp.symbols('z1:4')
lam1 = sp.Symbol('lam1')
I3 = sum(sp.exp(-lam1*zz[i])/sp.Mul(*[zz[j] - zz[i] for j in range(3) if j != i]) for i in range(3))
CHK['(64)H=1'] = sp.simplify(lam1*I3 + sum(sp.diff(I3, z) for z in zz)) == 0
def S1(n):
    return (-1)**(n*(n + 1)//2)
TRI = ([0, 1, 2], [(0, 1), (0, 2), (1, 2)])
zs2 = {e: sp.symbols('z%d%d_1 z%d%d_2' % (e + e)) for e in TRI[1]}
lam = [[F(3, 2), F(-2, 5)], [F(1, 3), F(7, 4)]]
red = sp_reduce(Graph(3, TRI[1]), D=2)
Ks = red.taylor(lam, [list(zs2[e]) for e in TRI[1]], 4)
ok64 = True
for v in (0, 1):
    for i in (0, 1):
        for m in range(4):
            Dv = sum(sp.diff(Ks[m + 1], zs2[e][i]) for e in TRI[1] if e[0] == v) - \
                sum(sp.diff(Ks[m + 1], zs2[e][i]) for e in TRI[1] if e[1] == v)
            ok64 &= sp.expand(sp.Rational(lam[v][i].numerator, lam[v][i].denominator)*Ks[m] + Dv) == 0
CHK['(64)H=2'] = ok64
print("(64): H=1, N=3: (lam1 + sum d_z) I_3 = 0 symbolic:", CHK['(64)H=1'], "; H=2 triangle (htk Taylor, symbolic z,"
      " orders 0-3, v = 1,2, both components):", ok64)

# ------------------------------------------------------------------ (111), (112)
t = {e: sp.Symbol('t%s' % e, positive=True) for e in ('12', '23', '24', '31', '43')}
z = {e: sp.Symbol('z%s' % e) for e in t}
ends = {'12': (1, 2), '23': (2, 3), '24': (2, 4), '31': (3, 1), '43': (4, 3)}
Bm = sp.Matrix([[(1 if ends[e][0] == v else 0) - (1 if ends[e][1] == v else 0) for v in (1, 2, 3)] for e in t])
Tinv = sp.diag(*[1/t[e] for e in t])
A = (Bm.T*Tinv*Bm).applyfunc(sp.simplify)
A111 = sp.Matrix([[1/t['12'] + 1/t['31'], -1/t['12'], -1/t['31']],
                  [-1/t['12'], 1/t['12'] + 1/t['23'] + 1/t['24'], -1/t['23']],
                  [-1/t['31'], -1/t['23'], 1/t['23'] + 1/t['31'] + 1/t['43']]])
Bz = Bm.T*Tinv*sp.Matrix([z[e] for e in t])
B112 = sp.Matrix([-z['12']/t['12'] + z['31']/t['31'], z['12']/t['12'] - z['23']/t['23'] - z['24']/t['24'],
                  z['23']/t['23'] - z['31']/t['31'] + z['43']/t['43']])
CHK['(111)'] = (A - A111).applyfunc(sp.simplify) == sp.zeros(3, 3)
CHK['(112)=-BTz'] = (Bz + B112).applyfunc(sp.simplify) == sp.zeros(3, 1)
print("(111): A = B^T T^-1 B (vertex 4 grounded):", CHK['(111)'], "; (112) = -(B^T T^-1 z) with B_ev = d_{v,e(0)} - d_{v,e(1)}:",
      CHK['(112)=-BTz'], "; with (152)'s verified exponent -lam.A^-1(B^T T^-1 z), (109)'s -lam.A^-1 (112) has the opposite sign")

# ------------------------------------------------------------------ (154)
u1, v1, u2, v2 = range(4)
dw = [{(u1,): 1, (v1,): sp.I}, {(u2,): 1, (v2,): sp.I}]
dwb = [{(u1,): 1, (v1,): -sp.I}, {(u2,): 1, (v2,): -sp.I}]
# d of (wb1 dwb2 - wb2 dwb1) ^ d^2w = 2 dwb1 dwb2 d^2w; Stokes on the unit ball
deta = ext(ext({(): 2}, ext(dwb[0], dwb[1])), ext(dw[0], dw[1]))
c4 = sp.simplify(deta.get((0, 1, 2, 3), 0))
flux = sp.simplify(c4*sp.pi**2/2/(2*sp.pi*sp.I)**2)
CHK['(154)'] = flux == -1
print("(154): d[(wb1 dwb2 - wb2 dwb1) d^2w] = %s d^4x, vol(B^4) = pi^2/2, so oint_{S^3} omega_BM = %s for the complex"
      " orientation du1 dv1 du2 dv2 (+1 for the opposite orientation)" % (c4, flux))

# ------------------------------------------------------------------ (164), (177)
x, y = sp.symbols('x y', positive=True)
i164 = sp.simplify(sp.integrate(sp.integrate((x + y + x*y)**sp.Rational(-3, 2), (y, 0, sp.oo)), (x, 0, sp.oo)))
i177 = sp.simplify(sp.integrate(sp.integrate(x*y*(x + y + x*y)**-3, (y, 0, sp.oo)), (x, 0, sp.oo)))
CHK['(164)'], CHK['(177)'] = i164 == 2*sp.pi, i177 == sp.Rational(1, 2)
print("(164) = %s; (177) = %s" % (i164, i177))

# ------------------------------------------------------------------ (167)-(171), (176), (179), (180)
T12, T13, T10, T23, T30 = ts5 = sp.symbols('t12 t13 t10 t23 t30', positive=True)
dt = {s: {(i,): 1} for i, s in enumerate(ts5)}
def wedge_all(*fs):
    out = {(): 1}
    for f in fs:
        out = ext(out, f)
    return out
def term(c, *syms):
    return {k: c*v for k, v in wedge_all(*[dt[s] for s in syms]).items()}
def fsum(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return out
def fsc(c, f):
    return {k: c*v for k, v in f.items()}
dVol = fsum(term(-1/(T12*T13*T10*T23), T12, T13, T10, T23), term(1/(T12*T13*T10*T30), T12, T13, T10, T30),
            term(-1/(T12*T13*T23*T30), T12, T13, T23, T30), term(1/(T12*T10*T23*T30), T12, T10, T23, T30),
            term(-1/(T13*T10*T23*T30), T13, T10, T23, T30))
Q1 = T13*T10 + T12*(T13 + T10)
Q2 = T23*(T10 + T30) + T12*(T13 + T10 + T30) + T13*(T10 + T23 + T30)
omB = fsc(T12*T13**2*T10*T23*T30/(64*sp.pi**2*(Q1*Q2)**sp.Rational(3, 2)), dVol)
omBpar = fsc(Q2**sp.Rational(-3, 2)/(8*sp.pi), fsum(
    term(T10 + T30, T12, T13), term(-(T10 + T30), T13, T23), term(T12 + T23, T13, T10), term(T12 + T23, T13, T30),
    term(-T13, T12, T10), term(-T13, T12, T30), term(T13, T10, T23), term(-T13, T23, T30)))
angA = fsum(term(-1/(T12*T13), T12, T13), term(1/(T12*T10), T12, T10), term(-1/(T13*T10), T13, T10))
omBperp = fsc(-T12*T13*T10/(8*sp.pi*Q1**sp.Rational(3, 2)), angA)
omC = fsc(sp.Symbol('lam')**2*(-(T12*T13*T10)**2)/Q1**3, angA)
omD = fsc(T12**2*T13**3*T10**2*T23*T30*sp.Symbol('lam')**2/(8*sp.pi*Q1**3*Q2**sp.Rational(3, 2)), dVol)
def same(f, g, pts=3):
    keys = set(f) | set(g)
    r2 = random.Random(5)
    for _ in range(pts):
        sub = {s: sp.Rational(r2.randint(1, 30), r2.randint(1, 9)) for s in ts5}
        sub[sp.Symbol('lam')] = sp.Rational(r2.randint(1, 9), 4)
        for k in keys:
            if abs(sp.N((f.get(k, 0) - g.get(k, 0)).subs(sub), 40)) > 1e-30:
                return False
    return True
CHK['(169)'] = same(ext(omBpar, omBperp), omB)
CHK['(180)printed'] = same(ext(omBperp, omC), omD)
p180, m180 = same(ext(omBpar, omC), omD), same(ext(omBpar, omC), fsc(-1, omD))
CHK['(180)par=Bpar'] = p180 or m180
print("(169): (170) ^ (171) = (167) with dVol_t (168) at 3 random points (40 digits):", CHK['(169)'])
print("(180): omega_{B,perp} ^ omega_C = (179)'s omega_D: %s (both factors live on dt12,dt13,dt10);"
      " omega_{B,par} ^ omega_C = omega_D: %s; = -omega_D: %s" % (CHK['(180)printed'], p180, m180))

# ------------------------------------------------------------------ (196)-(198), (240)-(243)
n, k, V, E = sp.symbols('n k V E')
sol = sp.solve([n*V - (n - 1)*E - n - 1, (n - 1)*(V + k) - (n - 2)*(E + k) - n], [V, E], dict=True)
CHK['(198)'] = len(sol) == 1 and sp.simplify(sol[0][E] - (1 - k*n)) == 0 and sp.simplify(sol[0][V] - (1 + k + sol[0][E])) == 0
CHK['tree'] = all(1 - kk*nn < 0 for nn in range(2, 8) for kk in range(1, 6)) and \
    sol[0][E].subs(k, 0) == 1 and sol[0][V].subs(k, 0) == 2
print("(196),(197) => (198) |E| = 1 - kn, |V| = 1 + k + |E|:", CHK['(198)'], "; n >= 2: |E| >= 0 forces k = 0, |V| = |E| + 1"
      " (a connected graph with |V| = |E| + 1 is a tree):", CHK['tree'])
eps = sp.Symbol('epsilon', positive=True)
ok243 = True
for Hh in (0, 1, 2):
    for Rr in (0, 1, 2):
        if Hh + Rr == 0:
            continue
        xs = sp.symbols('a1:%d' % (Rr + 1), real=True) if Rr else ()
        cs = sp.symbols('c1:%d' % (Hh + 1)) if Hh else ()
        cbs = sp.symbols('cb1:%d' % (Hh + 1)) if Hh else ()
        d = 2*Hh + Rr
        Kf = (sp.pi*eps)**sp.Rational(-d, 2)*sp.exp(-(sum(a**2 for a in xs) + sum(c*cb for c, cb in zip(cs, cbs)))/eps)
        lap = sum(sp.diff(Kf, a, 2) for a in xs)/4 + sum(sp.diff(Kf, c, cb) for c, cb in zip(cs, cbs))
        ok243 &= sp.simplify(lap - sp.diff(Kf, eps)) == 0
        rr = sp.Symbol('rr', positive=True)
        norm = (sp.pi*eps)**sp.Rational(-d, 2)*sp.integrate(sp.exp(-rr**2/eps), (rr, -sp.oo, sp.oo))**d
        ok243 &= sp.simplify(norm - 1) == 0
CHK['(240)-(243)'] = ok243
print("(240)-(243): nabla^2 K_eps = d_eps K_eps and int K_eps d^dx = 1 with d = 2H + R, (H,R) in {0,1,2}^2 \\ (0,0):", ok243)

print("checks:", " ".join("%s=%s" % (kk, v) for kk, v in CHK.items()))
expect_false = {'(180)printed', '(80)literal'}
ok = all((not v) if kk in expect_false else v for kk, v in CHK.items())
print("RESULT GKW 2403.13049: (64), (74), (75), (78)-(83), (86)-(101), (111), (164), (169)-(171), (177), (196)-(198),"
      " (240)-(243) reproduced; (112) = -(B^T T^-1 z) (exponent of (109) has the wrong sign); (94),(95) subscripts"
      " swapped; (78) signs hold with Gamma(S) edges in the order of Gamma; oint omega_BM = -1 in the complex orientation; (180) holds with omega_{D,par} = omega_{B,par}"
      " (printed omega_{B,perp} gives 0): %s" % ("PASS" if ok else "FAIL"))
