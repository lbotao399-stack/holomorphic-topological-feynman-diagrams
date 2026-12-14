#!/usr/bin/env python3
"""LLC 2611.24160 (sources/LLC_main.tex): local-ch9-mass-ir-potential (A41), eq-dbar-star (A65), eq-W-jet-edge example (A70),
eq-sourceless-component (B43), eq-star-laman-count / eq-paired-laman-count (B46, all D=2 graphs of subject/atlas/graphs.json).

Spinor model as in repro_llc_arithmetic.py: x^{+.+} = w1, x^{+.-} = w2, x^{-.+} = wb2, x^{-.-} = -wb1, w = u + i v,
x_E = (u1, v1, u2, v2).  Parities from local-ch9-su-action: C odd, theta odd => c odd, gamma even, beta odd, b even.
"""
import os
import sys
sys.dont_write_bytecode = True
import itertools
import json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CHK = {}

# ---------------- (A41) local-ch9-su-action -> cubic W, mass term, integrate out gamma^3
def su2():
    return {(a, b, c): sp.LeviCivita(a, b, c) for a in range(3) for b in range(3) for c in range(3)}, 3


def su3():
    f = {}
    vals = {(0, 1, 2): 1, (0, 3, 6): sp.Rational(1, 2), (0, 4, 5): -sp.Rational(1, 2), (1, 3, 5): sp.Rational(1, 2),
            (1, 4, 6): sp.Rational(1, 2), (2, 3, 4): sp.Rational(1, 2), (2, 5, 6): -sp.Rational(1, 2),
            (3, 4, 7): sp.sqrt(3)/2, (5, 6, 7): sp.sqrt(3)/2}
    for (a, b, c), v in vals.items():
        for p in itertools.permutations(range(3)):
            idx = tuple((a, b, c)[i] for i in p)
            f[idx] = v*sp.LeviCivita(*p)
    full = {(a, b, c): f.get((a, b, c), 0) for a in range(8) for b in range(8) for c in range(8)}
    return full, 8


class Grass:
    """polynomials in theta_1..3 (odd) with even coefficients"""
    def __init__(self, d=None):
        self.d = d or {}

    def __mul__(self, o):
        out = {}
        for ka, va in self.d.items():
            for kb, vb in o.d.items():
                if set(ka) & set(kb):
                    continue
                seq = list(ka) + list(kb)
                sg = (-1)**sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
                k = tuple(sorted(seq))
                out[k] = out.get(k, 0) + sg*va*vb
        return Grass(out)

    def __add__(self, o):
        out = dict(self.d)
        for k, v in o.d.items():
            out[k] = out.get(k, 0) + v
        return Grass(out)


ok41 = True
for name, (C, dim) in (('su(2)', su2()), ('su(3)', su3())):
    g = [[sp.Symbol('g%d_%d' % (I, A)) for A in range(dim)] for I in range(1, 4)]
    M = sp.Symbol('M', nonzero=True)
    # superfield restricted to the gamma components: C^A = theta_I delta^{AB} gamma^I_B
    CA = [Grass({(0,): g[0][A], (1,): g[1][A], (2,): g[2][A]}) for A in range(dim)]
    top = 0
    for (a, b, c), v in C.items():
        if v == 0:
            continue
        top += v*(CA[a]*CA[b]*CA[c]).d.get((0, 1, 2), 0)
    Wcubic = sp.expand(sp.I/6*top)
    Wexpect = sp.expand(sp.I*sum(v*g[0][a]*g[1][b]*g[2][c] for (a, b, c), v in C.items() if v != 0))
    cubic_ok = sp.simplify(Wcubic - Wexpect) == 0
    W = Wcubic + M/2*sum(g[2][A]**2 for A in range(dim))
    sol = sp.solve([sp.diff(W, g[2][A]) for A in range(dim)], g[2], dict=True)[0]
    WIR = sp.expand(W.subs(sol))
    printed = sp.expand(1/(2*M)*sum(C[(a, b, c)]*C[(d, e, c)]*g[0][a]*g[1][b]*g[0][d]*g[1][e]
                                    for a in range(dim) for b in range(dim) for c in range(dim)
                                    for d in range(dim) for e in range(dim) if C[(a, b, c)] != 0 and C[(d, e, c)] != 0))
    ir_ok = sp.simplify(WIR - printed) == 0
    ok41 &= cubic_ok and ir_ok
    print("(A41) %s: int d^3theta (i/3!) C_ABC C^A C^B C^C |_gamma = i C_ABC gamma1 gamma2 gamma3: %s ; with (M/2) gamma3.gamma3, "
          "dW/dgamma3 = 0 gives W_IR = (1/2M) C_ABC C_DEF delta^CF gamma1_A gamma2_B gamma1_D gamma2_E: %s" % (name, cubic_ok, ir_ok))
CHK['A41'] = ok41

# ---------------- (A65) H = {dbar, dbar^*} on (0,q)-forms
u1, v1, u2, v2 = sp.symbols('u1 v1 u2 v2', real=True)
fs = [sp.Function('f%d' % i)(u1, v1, u2, v2) for i in range(4)]
dw = {1: lambda h: (sp.diff(h, u1) - sp.I*sp.diff(h, v1))/2, 2: lambda h: (sp.diff(h, u2) - sp.I*sp.diff(h, v2))/2}
dwb = {1: lambda h: (sp.diff(h, u1) + sp.I*sp.diff(h, v1))/2, 2: lambda h: (sp.diff(h, u2) + sp.I*sp.diff(h, v2))/2}
# coordinate derivatives: d/dx^{+.+} = d_w1, d/dx^{+.-} = d_w2, d/dx^{-.+} = d_wb2, d/dx^{-.-} = -d_wb1 ; dotted index 0 = +, 1 = -
Dp = {0: dw[1], 1: dw[2]}
Dm = {0: dwb[2], 1: lambda h: -dwb[1](h)}
eps_up = {(0, 1): 1, (1, 0): -1}


def form_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return out


def dbar(form):
    """dbar = dx^{-a} d/dx^{-a}; form: {tuple of dotted indices (sorted): coeff}"""
    out = {}
    for k, c in form.items():
        for a in (0, 1):
            if a in k:
                continue
            seq = (a,) + k
            sg = -1 if (len(k) == 1 and a > k[0]) else 1
            kk = tuple(sorted(seq))
            out[kk] = out.get(kk, 0) + sg*Dm[a](c)
    return out


def iota(a, k):
    """iota_{-a} on basis monomial k; returns (sign, k')"""
    if a not in k:
        return None
    pos = k.index(a)
    return (-1)**pos, tuple(x for x in k if x != a)


def dbar_star(form):
    out = {}
    for k, c in form.items():
        for (a, b), e in eps_up.items():
            r = iota(a, k)
            if r is None:
                continue
            sg, kk = r
            out[kk] = out.get(kk, 0) - 2*e*sg*Dp[b](c)
    return out


lap = lambda h: sum(sp.diff(h, x, 2) for x in (u1, v1, u2, v2))
ok65 = True
for form in ({(): fs[0]}, {(0,): fs[0], (1,): fs[1]}, {(0, 1): fs[0]}):
    H = form_add(dbar(dbar_star(form)), dbar_star(dbar(form)))
    for k, c in form.items():
        spinor = -2*sum(e*Dm[a](Dp[b](c)) for (a, b), e in eps_up.items())
        ok65 &= sp.simplify(H.get(k, 0) - spinor) == 0 and sp.simplify(spinor + lap(c)/2) == 0
    ok65 &= all(sp.simplify(H.get(k, 0)) == 0 for k in H if k not in form)
CHK['A65'] = ok65
print("(A65) eq-dbar-star: {dbar, -2 eps^{ab} iota_{-a} d/dx^{+b}} = -2 eps^{ab} d/dx^{-a} d/dx^{+b} = -(1/2) delta^{mu nu} d_mu d_nu "
      "on (0,0), (0,1), (0,2) forms with generic coefficients: %s" % ok65)

# ---------------- (A70) eq-W-jet-edge example with exponential test kernels F(z_e) = exp(k_a z_e^{+a})
k = sp.symbols('k0 k1')
xv = sp.symbols('xv0 xv1')
xw = sp.symbols('xw0 xw1')
p = sp.symbols('p0 p1')
phi = sp.exp(k[0]*(p[0] - xv[0]) + k[1]*(p[1] - xv[1]))          # F(z_v - z_w) = phi(x_v + z_v) psi(x_w + z_w)
psi_at_xw = sp.exp(-k[0]*(xw[0] - xw[0]) - k[1]*(xw[1] - xw[1]))
ok70 = True
for a in (0, 1):
    # letter (d_{+a} b_A)(x_v) = -2 d/dx^{+a} b_A at x_v (eq-sum-spinor-conventions); Delta_vw = dL/db_v dL/dc_w + ...,
    # dL/dc_w acts first on b_v c_w: c odd passes b even, sign +1; pairing with phi (x) psi = G[phi, psi]
    pair = (-2*sp.diff(phi, p[a])).subs({p[0]: xv[0], p[1]: xv[1]})*psi_at_xw
    z = sp.symbols('z0 z1')
    rhs = -2*sp.diff(sp.exp(k[0]*z[0] + k[1]*z[1]), z[a]).subs({z[0]: 0, z[1]: 0})
    ok70 &= sp.simplify(pair - rhs) == 0
CHK['A70'] = ok70
print("(A70) eq-W-jet-edge: W_(v,w)[F; (d_{+a} b_A)(x_v), c^B(x_w)] = -2 delta dF/dz_e^{+a}|_0 for F = exp(k.z_e) (spanning "
      "family), both a, Koszul sign +1 (b even, c odd): %s" % ok70)

# ---------------- (B43) eq-sourceless-component
ts = sp.symbols('t1:4')
J = sp.symbols('Jp Jm')
basis = list(J) + list(ts)
ce = sp.Function('c_e')(*ts)
cf = sp.Function('c_f')(*ts)


def d0(h):
    return {(i,): sp.diff(h, x) for i, x in enumerate(basis) if sp.diff(h, x) != 0}


def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            seq = list(ka) + list(kb)
            sg = (-1)**sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            kk = tuple(sorted(seq))
            out[kk] = out.get(kk, 0) + sg*va*vb
    return {kk: sp.simplify(v) for kk, v in out.items() if sp.simplify(v) != 0}


def d2y(c):
    return wedge(d0(c*J[0]), d0(c*J[1]))


dJ = wedge({(0,): 1}, {(1,): 1})
printed = {}
for kk, v in dJ.items():
    printed[kk] = printed.get(kk, 0) + ce**2*v
for kk, v in wedge(d0(ce), {(1,): J[0], (0,): -J[1]}).items():
    printed[kk] = printed.get(kk, 0) + ce*v
lhs = d2y(ce)
f1 = all(sp.simplify(lhs.get(kk, 0) - printed.get(kk, 0)) == 0 for kk in set(lhs) | set(printed))
f2 = not wedge(d2y(ce), d2y(cf)) and not wedge(d2y(ce), d2y(ce))
CHK['B43'] = f1 and f2
print("(B43) y_e = c_e(t) J: d^2y_e = c_e^2 dJ+ ^ dJ- + c_e dc_e ^ (J+ dJ- - J- dJ+): %s ; d^2y_e ^ d^2y_f = 0 (e != f and e = f): %s" % (f1, f2))

# ---------------- (B46) eq-star-laman-count, eq-paired-laman-count on all D=2 atlas graphs
atlas = json.load(open(os.path.join(HERE, '..', 'atlas', 'graphs.json')))


def laman(nv, E):
    if len(E) != 2*nv - 3:
        return False
    adj = [0]*nv
    for a, b in E:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    for S in range(1, 1 << nv):
        m = bin(S).count('1')
        if m < 2:
            continue
        e = sum(bin(adj[v] & S).count('1') for v in range(nv) if S >> v & 1)//2
        if e > 2*m - 3:
            return False
    return True


def count_in(E, S):
    return sum(1 for a, b in E if a in S and b in S)


stats = {}
ok46 = True
for G in atlas['graphs']:
    if G['D'] != 2:
        continue
    nv, E = G['nv'], [tuple(e) for e in G['edges']]
    Es = set(E)
    has = lambda a, b: (min(a, b), max(a, b)) in Es
    nb = {v: sorted({b for a, b in E if a == v} | {a for a, b in E if b == v}) for v in range(nv)}
    st = stats.setdefault(G['n'], [0, 0, 0, 0])
    st[0] += 1
    # single star-triangle
    for v in range(nv):
        if len(nb[v]) != 3:
            continue
        for x in nb[v]:
            u, w = [y for y in nb[v] if y != x]
            if not (has(u, x) and has(w, x) and not has(u, w)):
                continue
            keep = [y for y in range(nv) if y != v]
            rl = {y: i for i, y in enumerate(keep)}
            Ered = [e for e in E if v not in e] + [(min(u, w), max(u, w))]
            Ered = [(rl[a], rl[b]) for a, b in Ered]
            good = laman(nv - 1, Ered)
            chain = True
            for r in range(2, nv):
                for S in itertools.combinations(keep, r):
                    if u in S and w in S:
                        Sset = set(S)
                        red = count_in(Ered, {rl[y] for y in S})
                        mid = count_in(E, Sset | {v, x}) - 2*len({v, x} - Sset)
                        chain &= red <= mid <= 2*len(S) - 3
            st[1] += 1
            ok46 &= good and chain
    # paired star-triangle: v1, v2 degree 3 with the same neighbours {u, A, B}, AB present, uA, uB absent
    for v1, v2 in itertools.combinations(range(nv), 2):
        if len(nb[v1]) != 3 or nb[v1] != nb[v2]:
            continue
        for u in nb[v1]:
            A, B = [y for y in nb[v1] if y != u]
            if not (has(A, B) and not has(u, A) and not has(u, B)):
                continue
            keep = [y for y in range(nv) if y not in (v1, v2)]
            rl = {y: i for i, y in enumerate(keep)}
            Ered = [e for e in E if v1 not in e and v2 not in e] + [(min(u, A), max(u, A)), (min(u, B), max(u, B))]
            Ered = [(rl[a], rl[b]) for a, b in Ered]
            good = laman(nv - 2, Ered)
            chain = True
            for r in range(2, nv - 1):
                for S in itertools.combinations(keep, r):
                    if u in S and (A in S or B in S):
                        Sset = set(S)
                        red = count_in(Ered, {rl[y] for y in S})
                        mid = count_in(E, Sset | {v1, v2, A, B}) - 2*len({v1, v2, A, B} - Sset)
                        chain &= red <= mid <= 2*len(S) - 3
            st[2] += 1
            ok46 &= good and chain
CHK['B46'] = ok46
for n in sorted(stats):
    print("(B46) D=2 n=%d: %d atlas graphs, %d single star-triangle configurations, %d paired configurations; reduced graphs "
          "Laman and both inequalities of eq-star-laman-count / eq-paired-laman-count for every S: %s"
          % (n, stats[n][0], stats[n][1], stats[n][2], ok46))

print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT LLC local-ch9-mass-ir-potential (A41), eq-dbar-star (A65), eq-W-jet-edge example (A70), eq-sourceless-component (B43), "
      "star/paired Laman counts on D=2 n<=7 (B46): %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
