#!/usr/bin/env python3
"""Propagator normalizations and arithmetic identities of Fernandez 2302.14292 (25)-(26), Bittleston 2211.06417 (5.7)-(5.9),
(6.12)-(6.30), semi-chiral 2306.01039 (17), Costello-Paquette 2201.02595 (9.0.10), (10.0.10)-(10.0.11),
2204.05301 (22).

Inputs from other replays: Wang Def 2 (repro_wang_kirchhoff.log line 13): dbar[((d-1)!/pi^d) omega_d/|z|^{2d}] = delta d^d zbar,
omega_d = sum_i (-1)^{i-1} zbar^i dzbar_hat_i, delta = Lebesgue delta on R^{2d};
Operatope (repro_operatope_z.log line 5): dbar[(xb2 dxb1 - xb1 dxb2)/|x|^4] = -pi^2 delta d^2 xbar.
Complex orientation: du1 dv1 ... dun dvn positive.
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
def wedge_all(fs):
    out = {(): sp.Integer(1)}
    for f in fs:
        out = ext(out, f)
    return out
def topcoef(n, holo_first):
    """coefficient of du1 dv1 ... dun dvn in d^nZ ^ d^nZbar (holo_first) or d^nZbar ^ d^nZ."""
    dZ = [{(2*i,): 1, (2*i + 1,): sp.I} for i in range(n)]
    dZb = [{(2*i,): 1, (2*i + 1,): -sp.I} for i in range(n)]
    f = wedge_all(dZ + dZb) if holo_first else wedge_all(dZb + dZ)
    return sp.simplify(f.get(tuple(range(2*n)), 0))

# ---- epsilon Zbar dZbar dZbar = 2 omega_3
Zb = sp.symbols('Zb1:4')
eps3 = {}
for i, j, k in itertools.permutations(range(3)):
    sgn = sp.LeviCivita(i, j, k)
    for kk, v in ext({(j,): 1}, {(k,): 1}).items():
        eps3[kk] = eps3.get(kk, 0) + sgn*Zb[i]*v
omega3 = {tuple(j for j in range(3) if j != i): (-1)**i*Zb[i] for i in range(3)}
CHK['eps=2omega'] = all(sp.simplify(eps3.get(k, 0) - 2*omega3.get(k, 0)) == 0 for k in set(eps3) | set(omega3))
c3_hol, c3_bar = topcoef(3, True), topcoef(3, False)
# P = eps Zbar dZbar dZbar/(4 pi^2 |Z|^6) = (pi/4) x Wang's ((2!/pi^3) omega_3/|Z|^6), so dbar P = (pi/4) delta d^3 Zbar
kP = sp.Rational(2, 4)/sp.pi**2/(2/sp.pi**3)
CHK['kP'] = sp.simplify(kP - sp.pi/4) == 0
# delta^(3) := c delta d^3 Zbar with int d^3Z ^ delta^(3) = 1  ->  c = 1/c3_hol ; (or int delta^(3) ^ d^3Z = 1 -> c = 1/c3_bar)
c_hol, c_bar = 1/c3_hol, 1/c3_bar
F7 = sp.simplify(kP/(2*sp.pi*sp.I)/c_hol)          # (1/2 pi i) dbar P in units of delta^(3) (hol-first normalization)
B22_hol, B22_bar = sp.simplify(kP/c_hol/(2*sp.pi*sp.I)), sp.simplify(kP/c_bar/(2*sp.pi*sp.I))
CHK['F7'] = F7 == -1
CHK['B22 bar-first'] = B22_bar == 1
print("eps_ijk Zb^i dZb^j dZb^k = 2 sum_i (-1)^{i-1} Zb^i dZb_hat_i:", CHK['eps=2omega'],
      "; d^3Z d^3Zb = %s d^6x, d^3Zb d^3Z = %s d^6x (complex orientation)" % (c3_hol, c3_bar))
print("Fernandez (25)-(26): P = (2pi)^-2 eps Zb dZb dZb/|Z|^6 = (pi/4) x Wang Def 2 (d=3); (1/2 pi i) dbar P = %s delta^(3)"
      " with int d^3Z delta^(3) = 1 (printed -1):" % F7, CHK['F7'])
print("Bittleston (5.9): dbar P = %s (2 pi i) deltabar with int d^3Z ^ deltabar = 1, %s (2 pi i) deltabar with"
      " int deltabar ^ d^3Z = 1 (printed +1)" % (B22_hol, B22_bar))
# (5.7)-(5.8): P = (1/8 pi^2) dbar^dagger (d^3 Zb/|Z|^4), dbar^dagger = -2 sum d_{Z^i} iota_{d/dZb^i}
Z = sp.symbols('Z1:4')
r2 = sum(a*b for a, b in zip(Z, Zb))
dd = {}
for i in range(3):
    key = tuple(j for j in range(3) if j != i)
    dd[key] = dd.get(key, 0) - 2*sp.diff(r2**-2, Z[i])*(-1)**i
CHK['(5.7)'] = all(sp.simplify(dd[k]/(8*sp.pi**2) - eps3[k]/(4*sp.pi**2*r2**3)) == 0 for k in eps3)
print("Bittleston (5.7)-(5.8): eps Zb dZb dZb/(4 pi^2 |Z|^6) = (8 pi^2)^-1 dbar^dagger(d^3Zb/|Z|^4) with"
      " dbar^dagger = -2 sum d_Z iota_dZb:", CHK['(5.7)'])

# ---- semi-chiral (17): P = (4 pi^2)^-1 (xb2 dxb1 - xb1 dxb2)/|x|^4  ->  dbar P = -(1/4) delta d^2 xbar
c2_bar = topcoef(2, False)
val = sp.simplify(-sp.Rational(1, 4)*c2_bar)          # coefficient a in dbar P = a delta4 d^2xb with int delta4 d^2xb d^2x = 1
CHK['2306(17)'] = val == -1
print("semi-chiral (17): dbar P = -(1/4) delta d^2xb; with delta4 normalized by int delta4 d^2xb ^ d^2x = 1"
      " (d^2xb d^2x = %s d^4x): dbar P = %s d^2xb delta4 (printed +1; +1 for the opposite orientation)" % (c2_bar, val))

# ---- Bittleston (6.12)-(6.30) arithmetic with mu^2 = (1/5!)(i/2pi)^2 (2.40)
mu2 = sp.Rational(1, 120)*(sp.I/(2*sp.pi))**2
mu12 = sp.Rational(3, 2)*mu2
apg = sp.simplify(-384*mu2)
a2g = sp.simplify(-384*mu12)
gam = sp.simplify(a2g - apg)
alp = sp.simplify(apg - gam)
bpd = sp.simplify(2*apg + sp.Rational(6, 5)/sp.pi**2)
CHK['B38'] = apg == sp.Rational(4, 5)/sp.pi**2
CHK['B39'] = bpd == sp.Rational(14, 5)/sp.pi**2
CHK['B41'] = a2g == sp.Rational(6, 5)/sp.pi**2 and alp == gam == sp.Rational(2, 5)/sp.pi**2 and bpd/2 == sp.Rational(7, 5)/sp.pi**2
print("Bittleston: mu^2 = %s; -384 mu^2 = %s (6.12): %s; 2(a+g) + 6/(5pi^2) = %s (6.26): %s; mu1^2 = 3mu^2/2:"
      " -384 mu1^2 = %s, alpha = gamma = %s, beta = delta = %s (6.28)-(6.30): %s; alpha, beta agree with B30, B31 [lit_bitt]"
      % (mu2, apg, CHK['B38'], bpd, CHK['B39'], a2g, alp, bpd/2, CHK['B41']))

# ---- Costello-Paquette 2201 (9.0.10), (10.0.10)-(10.0.11); 2204 (22)
zs = sp.symbols('z1:7')
z = sp.Symbol('z')
def PT(idx):
    return 1/sp.Mul(*[zs[idx[i]] - zs[idx[(i + 1) % len(idx)]] for i in range(len(idx))])
ok = True
for n in (3, 4, 5):
    ratio = sp.simplify(PT(list(range(n + 1)))/PT(list(range(n))))
    ok &= sp.simplify(ratio - (zs[n - 1] - zs[0])/((zs[n - 1] - zs[n])*(zs[n] - zs[0]))) == 0
CHK['2201(9.0.10)'] = ok
z1, z2, z3 = zs[:3]
cyc = [(z1, z2, z3), (z2, z3, z1), (z3, z1, z2)]
lin = sp.expand(sum((z - a)*(b - c) for a, b, c in cyc))
cub = sp.expand(sum((z - a)**3*(b - c)**3 for a, b, c in cyc) + 3*(z1 - z2)*(z1 - z3)*(z2 - z3)*(z - z1)*(z - z2)*(z - z3))
CHK['2201(10.0.10)'] = lin == 0 and cub == 0
print("CP 2201 (9.0.10): inserting z_{n+1} between z_n and z_1 multiplies 1/(z12..zn1) by z_{n1}/(z_{n,n+1} z_{n+1,1}),"
      " n = 3,4,5:", ok, "; (10.0.10)-(10.0.11): sum_cyc (z-z1) z23 = 0 and sum_cyc (z-z1)^3 z23^3 = -3 z12 z13 z23"
      " prod (z-zi):", CHK['2201(10.0.10)'])
h = sp.Symbol('h')
CHK['2204(22)'] = sp.simplify(h/((2*sp.pi*sp.I)**2*24) + h/(96*sp.pi**2)) == 0
print("CP 2204 (22): h/((2 pi i)^2 24) = -h/(96 pi^2):", CHK['2204(22)'])

print("checks:", " ".join("%s=%s" % (k, v) for k, v in CHK.items()))
ok = all(CHK.values())
print("RESULT Fernandez (25)-(26), Bittleston (5.7)-(5.9) [deltabar ordered before d^3Z], (6.12), (6.26), (6.28)-(6.30)"
      " arithmetic, semi-chiral (17) [orientation opposite to complex], CP 2201 (9.0.10), (10.0.10)-(10.0.11), CP 2204 (22): %s"
      % ("PASS" if ok else "FAIL"))
