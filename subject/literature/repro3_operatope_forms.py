#!/usr/bin/env python3
"""Operatope arXiv:2207.14321 rows 65 ((137) omega = rho(lambda^1) ^ rho(lambda^2)) and 71 ((150) omega^{H,T} = prod_i rho(lambda^i) ^ eta^T).

Direct fibre integration, no factorization assumed.  Graph: vertices 0..nv-1, root nv-1 (x_root = 0), oriented edges,
x_e = x_{e(0)} - x_{e(1)}.  Per edge the propagator of (146)/(153): pi^{-T/2} e^{-s^2 - x.y - y.z} d^H y d^T s,
y^i_e = xbar^i_e/t_e (holomorphic components), s^tau_e = x^tau_e/sqrt(t_e) (topological components).
Vertex measure prod_v e^{lambda_v.x_v} d^H x_v.
  holomorphic component i: the x^i_v integral gives delta(lambda^i - B^T y^i); the xbar^i_v integral then sets
    xbar^i = Lambda^{-1} lambda^i (Lambda = B^T t^{-1} B, det Lambda = U/prod t) with Jacobian 1/det Lambda;
  topological component tau: Gaussian integral over x^tau_v of e^{-x^T Lambda x} (Wick, <x_a x_b> = (Lambda^{-1})_ab/2).
Fibre top form ordered vertex by vertex, components in the order (H holomorphic, then T topological); fibre forms moved
to the front; the rest is a (N-1)-form in dt_e.  The same procedure on a single component gives rho(lambda^i) or eta.
Comparisons: full = eps * prod_i rho(lambda^i) ^ eta^T (eps = +-1 constant); rho(lambda^i) = e^{-y^i.z^i} U^{-1} prod_r psi^i_r
(psi^i_r = sum_e C_re y^i_e dt_e, htk cycle matrix); eta = pi^{-n/2} U^{-1/2} Pf(-1/2 dM M^{-1} dM); triangle: (152).
"""
import sys, os, random, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', '..', 'code')))
from fractions import Fraction as F
import sympy as sp
from htk import Graph
from htk import brute

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)
T0 = time.time()

# ------------------------------------------------------------------ Grassmann algebra (sympy coefficients)
def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            seq = list(ka) + list(kb)
            inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            k = tuple(sorted(seq))
            out[k] = out.get(k, 0) + (-1) ** inv * va * vb
    return {k: v for k, v in out.items() if v != 0}
def fadd(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}
def fscale(c, f):
    return {k: c * v for k, v in f.items()}

def det(M):
    return sp.Matrix(M).det()

class Setup:
    def __init__(self, nv, edges, comps, t, lam, z):
        """comps: list of 'h'/'t'; lam[c][v] (v < nv-1) and z[c][e] numbers for holomorphic components"""
        self.nv, self.edges, self.comps = nv, edges, comps
        self.N, self.m = len(edges), nv - 1
        self.n = self.N - self.m
        self.t = [sp.Rational(x) for x in t]
        g = self.m
        self.B = [[(1 if a == v else 0) - (1 if b == v else 0) for v in range(g)] for (a, b) in edges]
        self.Lam = sp.Matrix(g, g, lambda u, v: sum(self.B[e][u] * self.B[e][v] / self.t[e] for e in range(self.N)))
        self.Linv = self.Lam.inv()
        self.detL = self.Lam.det()
        self.U = sp.simplify(self.detL * sp.Mul(*self.t))
        self.lam, self.z = lam, z
        self.xs = {c: sp.symbols('x%d_0:%d' % (c, g)) for c in range(len(comps)) if comps[c] == 't'}
    def fibre_index(self, c, v, order):
        return order.index((c, v))
    def oneform(self, c, e, fib):
        """generator indices: fibre gens 0..len(fib)-1 (fib = ordered list of (c,v)), dt_e -> len(fib) + e"""
        nf = len(fib)
        te = self.t[e]
        f = {}
        if self.comps[c] == 'h':
            phi = self.Linv * sp.Matrix(self.lam[c])
            y = sum(self.B[e][v] * phi[v] for v in range(self.m)) / te
            for v in range(self.m):
                if self.B[e][v]:
                    f[(fib.index((c, v)),)] = sp.Rational(self.B[e][v]) / te
            f[(nf + e,)] = -y / te
        else:
            xe = sum(self.B[e][v] * self.xs[c][v] for v in range(self.m))
            for v in range(self.m):
                if self.B[e][v]:
                    f[(fib.index((c, v)),)] = sp.Rational(self.B[e][v])
            f[(nf + e,)] = -xe / (2 * te)
        return {k: v for k, v in f.items() if v != 0}
    def currents(self, c):
        phi = self.Linv * sp.Matrix(self.lam[c])
        return [sum(self.B[e][v] * phi[v] for v in range(self.m)) / self.t[e] for e in range(self.N)]
    def wick(self, poly, cset):
        """Gaussian expectation over x^c (c in cset), covariance Lambda^{-1}/2, of a polynomial"""
        syms = [s for c in cset for s in self.xs[c]]
        if not syms:
            return poly
        P = sp.Poly(sp.expand(poly), *syms)
        idx = {s: (c, v) for c in cset for v, s in enumerate(self.xs[c])}
        tot = 0
        for mon, co in P.terms():
            lst = []
            for s, k in zip(syms, mon):
                lst += [idx[s]] * k
            tot += co * self._moment(lst)
        return sp.expand(tot)
    def _moment(self, lst):
        if not lst:
            return sp.Integer(1)
        if len(lst) % 2:
            return sp.Integer(0)
        a, rest = lst[0], lst[1:]
        tot = 0
        for j, b in enumerate(rest):
            if a[0] == b[0]:
                tot += self.Linv[a[1], b[1]] / 2 * self._moment(rest[:j] + rest[j + 1:])
        return tot
    def integrate(self, cset):
        """fibre integral over the components cset (ordered); returns the dt-form {dt-key: coeff}"""
        fib = [(c, v) for v in range(self.m) for c in cset]
        nf = len(fib)
        el = {(): sp.Integer(1)}
        for e in range(self.N):
            for c in cset:     # per edge: d^H y then d^T s
                el = wedge(el, self.oneform(c, e, fib))
        out = {}
        for k, v in el.items():
            if tuple(k[:nf]) == tuple(range(nf)):
                dk = tuple(x - nf for x in k[nf:])
                out[dk] = out.get(dk, 0) + v
        tset = [c for c in cset if self.comps[c] == 't']
        scal = sp.Integer(1)
        for c in cset:
            if self.comps[c] == 'h':
                y = self.currents(c)
                scal *= sp.exp(-sum(y[e] * self.z[c][e] for e in range(self.N))) / self.detL
            else:
                scal *= sp.pi ** sp.Rational(-self.n, 2) / sp.sqrt(self.U)
        out = {k: sp.expand(self.wick(v, tset)) for k, v in out.items()}
        return {k: scal * v for k, v in out.items() if v != 0}
    def factorized(self):
        el = {(): sp.Integer(1)}
        for c in range(len(self.comps)):
            el = wedge(el, self.integrate([c]))
        return el
    def htk_forms(self, c, C):
        """htk: rho = e^{-y.z} U^{-1} prod_r psi_r;  eta = pi^{-n/2} U^{-1/2} Pf(-1/2 dM M^{-1} dM)"""
        n = len(C)
        if self.comps[c] == 'h':
            y = self.currents(c)
            el = {(): sp.exp(-sum(y[e] * self.z[c][e] for e in range(self.N))) / self.U}
            for r in range(n):
                el = wedge(el, {(e,): C[r][e] * y[e] for e in range(self.N) if C[r][e] * y[e] != 0})
            return el
        M = sp.Matrix(n, n, lambda r, s: sum(C[r][e] * C[s][e] * self.t[e] for e in range(self.N)))
        Mi = M.inv()
        dM = [[{(e,): sp.Integer(C[r][e] * C[s][e]) for e in range(self.N) if C[r][e] * C[s][e]} for s in range(n)] for r in range(n)]
        A = [[None] * n for _ in range(n)]
        for r in range(n):
            for s in range(n):
                acc = {}
                for a in range(n):
                    for b in range(n):
                        acc = fadd(acc, fscale(-Mi[a, b] / 2, wedge(dM[r][a], dM[s][b])))
                A[r][s] = acc
        def pf(idx):
            if not idx:
                return {(): sp.Integer(1)}
            if len(idx) % 2:
                return {}
            out = {}
            for j in range(1, len(idx)):
                term = wedge(A[idx[0]][idx[j]], pf(idx[1:j] + idx[j + 1:]))
                out = fadd(out, fscale((-1) ** (j + 1), term))
            return out
        return fscale(sp.pi ** sp.Rational(-n, 2) / sp.sqrt(sp.Matrix(M).det()), pf(list(range(n))))

def ratio(a, b):
    """constant c with a = c b (None if not proportional)"""
    keys = set(a) | set(b)
    if not keys:
        return 'both 0'
    c = None
    for k in keys:
        va, vb = sp.sympify(a.get(k, 0)), sp.sympify(b.get(k, 0))
        if vb == 0:
            if sp.simplify(va) != 0:
                return None
            continue
        r = sp.simplify(va / vb)
        if c is None:
            c = r
        elif sp.simplify(r - c) != 0:
            return None
    return c

rng = random.Random(22071432165)
def rpos():
    return sp.Rational(rng.randint(1, 9), rng.randint(1, 5))
def rint():
    return sp.Integer(rng.choice([-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6]))

GRAPHS = {
    'triangle': (3, [(0, 2), (1, 2), (0, 1)]),                          # Appendix A labelling: e1 = x1, e2 = x2, e3 = x1 - x2
    'bitriangle': (4, [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),        # (86), vertices 1,2,3,4 -> 0..3, root 4
    'square': (4, [(0, 1), (0, 2), (1, 3), (2, 3)]),                    # (78), D = 3: 3|V| = 2|E| + 4
}
CASES = [('triangle', 'hh'), ('triangle', 'ht'), ('triangle', 'tt'), ('bitriangle', 'hh'), ('bitriangle', 'ht'), ('bitriangle', 'tt'),
         ('square', 'hhh'), ('square', 'hht'), ('square', 'htt')]
print("== rows 65, 71: direct fibre integral vs prod_i rho(lambda^i) ^ eta^T")
eta_odd_zero = True
for gname, comps in CASES:
    nv, edges = GRAPHS[gname]
    N, m = len(edges), nv - 1
    G = Graph(nv, edges)
    C = G.cycle_matrix()
    res = []
    for trial in range(2):
        t = [rpos() for _ in range(N)]
        lam = [[rint() for _ in range(m)] for _ in comps]
        z = [[rint() for _ in range(N)] for _ in comps]
        S = Setup(nv, edges, list(comps), t, lam, z)
        full = S.integrate(list(range(len(comps))))
        fac = S.factorized()
        eps = ratio(full, fac)
        kap = [ratio(S.integrate([c]), S.htk_forms(c, C)) for c in range(len(comps))]
        res.append((eps, kap, len(full)))
        if comps == 'tt' and gname == 'bitriangle':
            eta1 = S.integrate([0])
            etaeta = (len(eta1) > 0, wedge(eta1, eta1) == {}, full == {})
    n = N - m
    eps_vals = sorted({str(r[0]) for r in res})
    kap_vals = sorted({str(k) for r in res for k in r[1]})
    ok = all(r[0] in (1, -1, 'both 0') for r in res) and len(eps_vals) == 1
    if 't' in comps and n % 2 == 1:
        eta_odd_zero &= all(r[0] == 'both 0' for r in res)
    rec('65' if comps == 'hh' else '71', ok)
    print("  %-10s (H,T)=(%d,%d), n=%d: full = eps * prod rho ^ eta^T with eps = %s; single-component form / htk (rho: e^{-y.z}U^{-1}prod psi,"
          " eta: pi^{-n/2}U^{-1/2}Pf) = %s; nonzero dt-components of full: %s  (%.1f s)"
          % (gname, comps.count('h'), comps.count('t'), n, eps_vals, kap_vals, [r[2] for r in res], time.time() - T0))
rec('71', eta_odd_zero)
print("  topological factor eta vanishes for odd loop number (triangle, square): %s" % eta_odd_zero)
print("  side (136): bitriangle, (H,T)=(0,2): eta != 0: %s; eta ^ eta = 0: %s; direct omega^2d = 0: %s" % etaeta)

# ------------------------------------------------------------------ triangle vs (152)
print("== (152): omega_tri = rho(lambda^1) ^ rho(lambda^2)")
ok152 = []
for trial in range(3):
    t = [rpos() for _ in range(3)]
    lam = [[rint(), rint()], [rint(), rint()]]      # lam[i][v]: component i of lambda_v, v = vertex 1, 2
    z = [[rint() for _ in range(3)], [rint() for _ in range(3)]]
    S = Setup(3, GRAPHS['triangle'][1], ['h', 'h'], t, lam, z)
    om = S.factorized()
    t1, t2, t3 = t
    st = t1 + t2 + t3
    l1 = [lam[0][0], lam[1][0]]; l2 = [lam[0][1], lam[1][1]]
    zz = [[z[0][e], z[1][e]] for e in range(3)]
    dotp = lambda a, b: a[0] * b[0] + a[1] * b[1]
    vadd = lambda a, b: [a[0] + b[0], a[1] + b[1]]
    vsub = lambda a, b: [a[0] - b[0], a[1] - b[1]]
    expo = -dotp([(t1 * (zz[1][i] + zz[2][i]) + (t2 + t3) * zz[0][i]) / st for i in (0, 1)], l1) \
           - dotp([((t1 + t3) * zz[1][i] + t2 * (zz[0][i] - zz[2][i])) / st for i in (0, 1)], l2)
    w12 = l1[0] * l2[1] - l1[1] * l2[0]
    pref = -sp.exp(expo) * w12 / st ** 3
    f152 = {(1, 2): pref * t1, (0, 2): -pref * t2, (0, 1): pref * t3}
    ok152.append(ratio(om, f152))
    # htk density at z = 0: omega = D(t) iota_E(dt0 dt1 dt2), iota_E = sum_j (-1)^j t_j dt^_j
    S0 = Setup(3, GRAPHS['triangle'][1], ['h', 'h'], t, lam, [[0, 0, 0], [0, 0, 0]])
    D = brute.density(Graph(3, GRAPHS['triangle'][1]), [F(int(x.p), int(x.q)) for x in t],
                      [[F(int(lam[0][v])), F(int(lam[1][v]))] for v in range(2)]).rational()
    Dform = {(1, 2): sp.Rational(D.numerator, D.denominator) * t1, (0, 2): -sp.Rational(D.numerator, D.denominator) * t2,
             (0, 1): sp.Rational(D.numerator, D.denominator) * t3}
    ok152.append(('htk', ratio(S0.factorized(), Dform)))
print("  rho(lambda^1) ^ rho(lambda^2) / (152) [edges e1 = x1+z1, e2 = x2+z2, e3 = x1-x2+z3; dt^_i omits dt_i]; and / htk D(t) iota_E vol at z=0:", ok152)
rec('65', all(r == 1 for r in ok152[0::2]))

rows = ['65', '71']
print("checks: Grassmann algebra (sympy exact), delta-function and Gaussian fibre integrals, htk cycle matrices and brute.density")
print("rows PASS:", [r for r in rows if OK.get(r)], "; FAIL:", [r for r in rows if not OK.get(r)])
print("RESULT Operatope (137), (150): replay %s" % ("PASS" if all(OK.get(r) for r in rows) else "FAIL"))
