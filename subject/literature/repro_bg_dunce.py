#!/usr/bin/env python3
"""Balduf-Gaiotto 2408.03192 Example 13 (dunce's cap, T = 1):
  alpha_BG = pi [a4(da1 da3 + da2 da3) - a3(da1 da4 + da2 da4) + (a1 + a2) da3 da4] / (8 psi^{3/2}),
  psi = a1a3 + a2a3 + a1a4 + a2a4 + a3a4.
Route A (REPO topological circuit code explore/circuit-general/topological/tb.py, read-only), exact at rational t:
  a_e = t_e, x_v = tau_v/2, s_e = eta_e;  alpha_BG = pi^{|E|/2} * (fiber integral of prod_e Theta_e) * eps,
  fiber integral (dtau_v in front) = (2 sqrt pi)^{-L} U^{-1/2} Phi_GKW            [tb.gkw_fiber],
  Phi_GKW = (-1)^L det(G)^{-1} Pf,  rho_L = U^{-1/2} Pf                            [tb.rho_pfaffian],
  eps = (-1)^{(|V|-1) L}  (BG: dx_v moved to the right, (2.9) and Ex. 8; GKW/tb: dtau_v in front).
  |V| = 3, |E| = 4, L = 2:  alpha_BG = (pi/4) det(G)^{-1} Pf / sqrt(U),  U = psi.
  Ex. 13  <=>  N = 2 det(G)^{-1} U Pf = 2 U Phi_GKW   (N = numerator 2-form).
Route B: definition (1.3), symbolic Gaussian integral (sympy), independent of REPO.
BG labels: v1, v2, v3 = v_*;  e1: v2 -> v1, e2: v3 -> v1, e3: v3 -> v2, e4: v3 -> v2  (Ex. 2 reduced incidence).
tb labels: vertex v_k -> k-1, root 2;  edge (e0, e1) = (v^+, v^-)  since B[e][v] = [v == e0] - [v == e1].
"""
import sys, os, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("REPO_ROOT", os.path.normpath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(REPO, "explore", "circuit-general", "topological"))
from fractions import Fraction as Fr
import sympy as sp
import sympy.combinatorics
import tb

EDGES_TB = [(0, 1), (0, 2), (1, 2), (1, 2)]
G = tb.Graph(3, EDGES_TB)
C = G.cycle_matrix()
dG = tb.det_G_sign(G, C)
NV, NE = 3, 4
L = NE - NV + 1

def mask(i, j):
    return (1 << i) | (1 << j)

def printed_N(a):
    a1, a2, a3, a4 = a
    return {mask(0, 2): a4, mask(1, 2): a4, mask(0, 3): -a3, mask(1, 3): -a3, mask(2, 3): a1 + a2}

def psi(a):
    a1, a2, a3, a4 = a
    return a1*a3 + a2*a3 + a1*a4 + a2*a4 + a3*a4

def clean(f):
    return {k: v for k, v in f.items() if v != 0}

print("Route A: tb, L = %d, det G = %s, eps = (-1)^{(|V|-1)L} = %d" % (L, dG, (-1) ** ((NV - 1) * L)))
rng = random.Random(20261214)
okA = True
for trial in range(6):
    t = tb.rand_t(NE, rng)
    D = tb.TopoData(G, t, C)
    assert D.U == psi(t)
    pf = D.rho_pfaffian()
    gk = D.gkw_fiber()
    lhs_pf = clean({k: 2 * D.U * v / dG for k, v in pf.items()})
    lhs_gk = clean({k: 2 * D.U * v for k, v in gk.items()})
    N = clean({k: Fr(v) for k, v in printed_N(t).items()})
    ok = (lhs_pf == N) and (lhs_gk == N)
    okA &= ok
    print("  t = %s: 2 U det(G)^-1 Pf == N: %s;  2 U Phi_GKW == N: %s" % ([str(x) for x in t], lhs_pf == N, lhs_gk == N))

print("Route B: definition (1.3), dx moved to the right")
a = sp.symbols('a1:5', positive=True)
x1, x2 = sp.symbols('x1 x2', real=True)
X = {1: x1, 2: x2, 3: 0}
BG_EDGES = [(2, 1), (3, 1), (3, 2), (3, 2)]          # (v^-, v^+)
GEN = ['da1', 'da2', 'da3', 'da4', 'dx1', 'dx2']
def wedge(f, g):
    out = {}
    for k1, c1 in f.items():
        for k2, c2 in g.items():
            if set(k1) & set(k2):
                continue
            arr = list(k1 + k2)
            sgn = 1
            for i in range(len(arr)):
                for j in range(len(arr) - 1 - i):
                    if GEN.index(arr[j]) > GEN.index(arr[j + 1]):
                        arr[j], arr[j + 1] = arr[j + 1], arr[j]
                        sgn = -sgn
            key = tuple(arr)
            out[key] = sp.expand(out.get(key, 0) + sgn*c1*c2)
    return {k: v for k, v in out.items() if v != 0}
form = {(): sp.Integer(1)}
expo = 0
for e, (vm, vp) in enumerate(BG_EDGES):
    d = X[vp] - X[vm]
    expo += d**2/a[e]
    ds = {('da%d' % (e + 1),): -sp.Rational(1, 2)*d*a[e]**sp.Rational(-3, 2)}
    for v, xv in ((1, x1), (2, x2)):
        c = sp.diff(d, xv)
        if c != 0:
            ds[('dx%d' % v,)] = c/sp.sqrt(a[e])
    form = wedge(form, ds)
# int e^{-x^T Lm x} p(x) d^2x = pi / sqrt(det Lm) * E[p],  cov = Lm^{-1}/2  (Wick)
Lm = sp.Matrix(2, 2, lambda i, j: sp.diff(expo, (x1, x2)[i], (x1, x2)[j])/2)
cov = sp.simplify(Lm.inv()/2)
def gauss_E(poly):
    P = sp.Poly(sp.expand(poly), x1, x2)
    tot = 0
    for (m1, m2), cf in P.terms():
        idx = [0]*m1 + [1]*m2
        def wick(ix):
            if not ix:
                return sp.Integer(1)
            if len(ix) % 2:
                return sp.Integer(0)
            first, rest = ix[0], ix[1:]
            return sum(cov[first, rest[j]]*wick(rest[:j] + rest[j+1:]) for j in range(len(rest)))
        tot += cf*wick(idx)
    return tot
Lex3 = sp.Matrix([[1/a[0] + 1/a[1], -1/a[0]], [-1/a[0], 1/a[0] + 1/a[2] + 1/a[3]]])
print("  Ex. 3 reduced Laplacian:", sp.simplify(Lm - Lex3) == sp.zeros(2, 2))
psi_ij = sp.simplify(Lm.inv()*psi(a))          # (4.6): (L^-1)_ij = (-1)^{i+j} psi^{i,j}/psi
ex15 = {(0, 0): (a[0]*a[2] + a[0]*a[3] + a[2]*a[3])*a[1], (0, 1): -a[1]*a[2]*a[3], (1, 1): (a[0] + a[1])*a[2]*a[3]}
print("  Ex. 15 psi^{i,j} via (4.6):", all(sp.simplify((-1)**(i + j)*psi_ij[i, j] - v) == 0 for (i, j), v in ex15.items()))
detL = sp.factor(Lm.det())
assert sp.simplify(detL*a[0]*a[1]*a[2]*a[3] - psi(a)) == 0
res = {}
for k, c in form.items():
    if k[-2:] != ('dx1', 'dx2'):
        continue
    val = sp.pi/sp.sqrt(detL)*gauss_E(c)
    res[k[:-2]] = sp.simplify(val)
pN = printed_N(a)
names = {mask(0, 2): ('da1', 'da3'), mask(1, 2): ('da2', 'da3'), mask(0, 3): ('da1', 'da4'),
         mask(1, 3): ('da2', 'da4'), mask(2, 3): ('da3', 'da4')}
printed = {names[m]: sp.pi*v/(8*psi(a)**sp.Rational(3, 2)) for m, v in pN.items()}
keys = set(res) | set(printed)
okB = all(sp.simplify(res.get(k, 0) - printed.get(k, 0)) == 0 for k in keys)
for k in sorted(keys):
    print("  %s ^ %s: %s" % (k[0], k[1], sp.factor(res.get(k, 0))))
print("  equals Ex. 13: %s" % okB)
# Ex. 21: alpha ^ alpha = 0 (coefficient of da1 da2 da3 da4)
order = ['da1', 'da2', 'da3', 'da4']
aa = 0
for k1, c1 in res.items():
    for k2, c2 in res.items():
        if set(k1) & set(k2):
            continue
        perm = [order.index(g) for g in k1 + k2]
        sgn = sp.combinatorics.Permutation(perm).signature()
        aa += sgn*c1*c2
print("  Ex. 21 alpha ^ alpha:", sp.simplify(aa))
print("RESULT alpha_BG(dunce's cap) = pi[a4(da1da3+da2da3) - a3(da1da4+da2da4) + (a1+a2)da3da4]/(8 psi^{3/2}):"
      " route A (tb) %s, route B (definition) %s" % ("MATCH" if okA else "DIFFER", "MATCH" if okB else "DIFFER"))
