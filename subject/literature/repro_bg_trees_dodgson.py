#!/usr/bin/env python3
"""Balduf-Gaiotto 2408.03192: integrand steps, tree formula and Dodgson identities.

Definitions used (paper App. A, B and (2.7)-(2.9)):
  edge e = (v^- -> v^+), reduced incidence I[e][v] = [v = v^+] - [v = v^-], v_* = last vertex, x_* = 0;
  rho_e = (I x)_e da_e - 2 a_e (I dx)_e;  Pbar = rho_1 ^ ... ^ rho_E  (generators da_1..da_E, dx_1..dx_n);
  alpha = [(-2)^E prod a_e^{3/2}]^{-1} int_{R^n} e^{-x^T Lap x} Pbar,  Lap = I^T D^{-1} I, dx moved to the right;
  int e^{-x Lap x} p d^n x = pi^{n/2} det(Lap)^{-1/2} E[p],  E = Gaussian moments with covariance Lap^{-1}/2;
  M = [[D, I], [-I^T, 0]],  psi = det M,  psi^{A,B} = det M(A,B) (rows A, columns B removed; vertex v -> row E+v).
alpha is computed here from the definition (brute exterior product + Wick moments), independent of the
tree expansion (3.5)/(4.1); the printed statements are then compared with it.
"""
import itertools, random, sys
from fractions import Fraction as Fr
from math import factorial, comb
import sympy as sp

sys.setrecursionlimit(10000)
OK = {}

def check(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)

# ------------------------------------------------------------------ exterior algebra
def wedge(f, g):
    out = {}
    for k1, c1 in f.items():
        s1 = set(k1)
        for k2, c2 in g.items():
            if s1 & set(k2):
                continue
            arr = list(k1 + k2)
            inv = sum(1 for i in range(len(arr)) for j in range(i + 1, len(arr)) if arr[i] > arr[j])
            key = tuple(sorted(arr))
            out[key] = out.get(key, 0) + (-1) ** inv * c1 * c2
    return {k: v for k, v in out.items() if v != 0}

class G:
    def __init__(self, nv, edges):
        self.nv, self.edges = nv, list(edges)      # vertices 1..nv, v_* = nv; edges (tail, head)
        self.E, self.n = len(edges), nv - 1
        self.L = self.E - self.nv + 1
    def I(self):
        return [[(1 if v == h else 0) - (1 if v == t else 0) for v in range(1, self.nv)] for (t, h) in self.edges]

def pbar(g, a, X):
    """Pbar with da_e -> generator e (0-based), dx_v -> generator E+v-1; only terms with all n dx survive if full."""
    I = g.I()
    form = {(): sp.Integer(1)}
    for e in range(g.E):
        Ix = sum(I[e][v] * X[v] for v in range(g.n))
        rho = {}
        if Ix != 0:
            rho[(e,)] = Ix
        for v in range(g.n):
            if I[e][v]:
                rho[(g.E + v,)] = rho.get((g.E + v,), 0) - 2 * a[e] * I[e][v]
        form = wedge(form, rho)
    return {k: sp.expand(v) for k, v in form.items()}

def wick(cov, idx):
    if not idx:
        return sp.Integer(1)
    if len(idx) % 2:
        return sp.Integer(0)
    f, rest = idx[0], idx[1:]
    return sum(cov[f, rest[j]] * wick(cov, rest[:j] + rest[j + 1:]) for j in range(len(rest)))

def lap(g, a):
    I = sp.Matrix(g.I())
    return I.T * sp.diag(*[1 / x for x in a]) * I

def alpha_def(g, a):
    """alpha from the definition (2.9): dict {tuple of edges (0-based, increasing): coefficient}."""
    X = sp.symbols('x1:%d' % (g.n + 1))
    P = pbar(g, a, X)
    Lm = lap(g, a)
    cov = Lm.inv() / 2
    pref = sp.pi ** sp.Rational(g.n, 2) / ((-2) ** g.E * sp.Mul(*[x ** sp.Rational(3, 2) for x in a]) * sp.sqrt(Lm.det()))
    full = tuple(range(g.E, g.E + g.n))
    out = {}
    for k, c in P.items():
        if k[len(k) - g.n:] != full:
            continue
        poly = sp.Poly(c, *X)
        val = 0
        for mon, cf in poly.terms():
            idx = [i for i, p in enumerate(mon) for _ in range(p)]
            val += cf * wick(cov, idx)
        out[k[:len(k) - g.n]] = sp.simplify(pref * val)
    return {k: v for k, v in out.items() if v != 0}, P

def Mmat(g, a):
    I = sp.Matrix(g.I())
    return sp.Matrix(sp.BlockMatrix([[sp.diag(*a), I], [-I.T, sp.zeros(g.n, g.n)]]))

def dodgson(M, A, B):
    rows = [i for i in range(M.rows) if i not in A]
    cols = [j for j in range(M.cols) if j not in B]
    return M.extract(rows, cols).det(method='bareiss')

def spanning_trees(g):
    out = []
    for T in itertools.combinations(range(g.E), g.n):
        sub = sp.Matrix([g.I()[e] for e in T])
        d = sub.det()
        if d != 0:
            out.append((T, d))
    return out

# ------------------------------------------------------------------ 1. dunce's cap, Ex. 7, 9-14, 17, 18
print("1. dunce's cap (Ex. 2): e1: v2->v1, e2: v3->v1, e3: v3->v2, e4: v3->v2, v_* = v3")
cap = G(3, [(2, 1), (3, 1), (3, 2), (3, 2)])
a = sp.symbols('a1:5', positive=True)
x1, x2 = X2 = sp.symbols('x1 x2')
P = pbar(cap, a, X2)
D1, D2, D3, D4, Dx1, Dx2 = range(6)
a1, a2, a3, a4 = a
ex7 = {(D2, D3, Dx1, Dx2): 4*a1*a4*x1*x2 + 0, (D2, D4, Dx1, Dx2): -4*a1*a3*x1*x2,
       (D1, D3, Dx1, Dx2): -4*a2*a4*x1*x2 + 4*a2*a4*x2**2, (D1, D4, Dx1, Dx2): -4*a2*a3*x2**2 + 4*a2*a3*x1*x2,
       (D3, D4, Dx1, Dx2): 4*a1*a2*x2**2, (D1, D2, D4, Dx2): 2*a3*x1**2*x2 - 2*a3*x1*x2**2,
       (D1, D2, D3, Dx2): -2*a4*x1**2*x2 + 2*a4*x1*x2**2, (D2, D3, D4, Dx1): 2*a1*x1*x2**2,
       (D2, D3, D4, Dx2): -2*a1*x1*x2**2, (D1, D3, D4, Dx1): -2*a2*x1*x2**2 + 2*a2*x2**3,
       (D1, D2, D3, D4): -x1*x2**3 + x1**2*x2**2}
nmon = sum(len(sp.Add.make_args(v)) for v in P.values())
same7 = set(P) == set(ex7) and all(sp.expand(P[k] - ex7[k]) == 0 for k in P)
print("   Ex. 7: Pbar monomials computed %d (printed 17); Pbar == printed (2.8) expansion: %s" % (nmon, same7))
check('ex7', same7 and nmon == 17)
ex9 = {(D2, D4): -4*a1*a3*x1*x2, (D2, D3): 4*a1*a4*x1*x2, (D1, D3): -4*a2*a4*x1*x2 + 4*a2*a4*x2**2,
       (D1, D4): 4*a2*a3*x1*x2 - 4*a2*a3*x2**2, (D3, D4): 4*a1*a2*x2**2}
Pfull = {k[:2]: v for k, v in P.items() if k[2:] == (Dx1, Dx2)}
same9 = set(Pfull) == set(ex9) and all(sp.expand(Pfull[k] - ex9[k]) == 0 for k in Pfull)
print("   Ex. 9: P_Gamma (dx1 dx2 part) == printed: %s" % same9)
check('ex9', same9)
trees = spanning_trees(cap)
tset = [tuple(e + 1 for e in T) for T, _ in trees]
print("   Ex. 10-11: spanning trees", tset, "(printed {1,3},{1,4},{1,2},{2,3},{2,4})")
check('ex11', sorted(tset) == sorted([(1, 3), (1, 4), (1, 2), (2, 3), (2, 4)]))
# flags: for each non-special vertex choose an incident edge, all edges distinct
flags = [c for c in itertools.product(*[[e for e in range(4) if cap.I()[e][v]] for v in range(2)]) if len(set(c)) == 2]
print("   Ex. 10: flag selections %d, edge sets = spanning trees: %s" %
      (len(flags), sorted(tuple(sorted(e + 1 for e in c)) for c in flags) == sorted(tset)))
check('ex10', len(flags) == 5 and sorted(tuple(sorted(e + 1 for e in c)) for c in flags) == sorted(tset))
print("   Ex. 12 / Lemma 3: T, det I[T], (-1)^{sum_{e notin T} e - L/2} det I[T], sign of coefficient in Pbar")
printed_sgn = {(1, 3): -1, (1, 4): 1, (1, 2): 1, (2, 3): 1, (2, 4): -1}
for T, d in trees:
    Tb = tuple(e for e in range(4) if e not in T)
    s = (-1) ** (sum(e + 1 for e in Tb) - cap.L // 2) * d
    # coefficient of da_{Tbar} dx1 dx2 from the T-term of (3.5): sgn(T) prod_{e notin T}(Ix)_e prod_{e in T}(-2a_e)
    XT = sp.Mul(*[sum(cap.I()[e][v] * X2[v] for v in range(2)) for e in Tb])
    pred = s * XT * sp.Mul(*[-2 * a[e] for e in T])
    # the T-term is the part of Pfull[Tbar] with prod_{e in T} a_e; compare via substitution a_e -> a_e for e in T only
    Tn = tuple(e + 1 for e in T)
    print("     T=%s det=%s sgn=%+d printed %+d" % (Tn, d, s, printed_sgn[Tn]))
    check('ex12', s == printed_sgn[Tn] and d == 1)
# (3.5) reassembled equals Pfull
P35 = {}
for T, d in trees:
    Tb = tuple(e for e in range(4) if e not in T)
    s = (-1) ** (sum(e + 1 for e in Tb) - cap.L // 2) * d
    XT = sp.Mul(*[sum(cap.I()[e][v] * X2[v] for v in range(2)) for e in Tb])
    P35[Tb] = sp.expand(P35.get(Tb, 0) + s * XT * sp.Mul(*[-2 * a[e] for e in T]))
ok35 = all(sp.expand(P35.get(k, 0) - Pfull.get(k, 0)) == 0 for k in set(P35) | set(Pfull))
print("   (3.5) with Lemma 3 signs == P_Gamma: %s" % ok35)
check('lemma3', ok35)
ex14 = {(1, 3): x1*x2, (1, 4): x1*x2, (1, 2): x2**2, (2, 3): x1*x2 - x2**2, (2, 4): x1*x2 - x2**2}
okx = all(sp.expand(sp.Mul(*[sum(cap.I()[e][v] * X2[v] for v in range(2)) for e in range(4) if e + 1 not in T]) - p) == 0
          for T, p in ex14.items())
print("   Ex. 14: X_T == printed: %s" % okx)
check('ex14', okx)
al, _ = alpha_def(cap, a)
psi = a1*a3 + a2*a3 + a1*a4 + a2*a4 + a3*a4
M = Mmat(cap, a)
check('def5', sp.expand(M.det() - psi) == 0 and sp.simplify(lap(cap, a).det() * a1*a2*a3*a4 - psi) == 0)
# Lemma 8 / (4.6)
Li = lap(cap, a).inv()
dv = {(i, j): dodgson(M, [4 + i], [4 + j]) for i in range(2) for j in range(2)}
ok8 = all(sp.simplify(Li[i, j] - (-1) ** (i + j) * dv[(i, j)] / psi) == 0 for i in range(2) for j in range(2))
ex15 = {(0, 0): (a1*a3 + a1*a4 + a3*a4)*a2, (0, 1): -a2*a3*a4, (1, 1): (a1 + a2)*a3*a4}
ok15 = all(sp.expand(dv[k] - v) == 0 for k, v in ex15.items())
degs = (sp.Poly(psi, *a).total_degree(), {sp.Poly(dv[k], *a).total_degree() for k in dv})
print("   Lemma 8 / (4.6): (Lap^-1)_ij = (-1)^{i+j} psi^{i,j}/psi: %s; Ex. 15 psi^{i,j}: %s; deg psi, deg psi^{ij} = %s"
      % (ok8, ok15, degs))
check('lemma8', ok8 and ok15 and degs == (2, {3}))
# Ex. 17: (sum (-1)^{j+k} psi^{jk} d_j d_k) on the two monomials (without the sign, as printed)
D2op = lambda f: sum(dv[(min(j, k), max(j, k))] * sp.diff(f, X2[j], X2[k]) for j in range(2) for k in range(2))
ok17 = sp.expand(D2op(x1*x2) - 2*dv[(0, 1)]) == 0 and sp.expand(D2op(x2**2) - 2*dv[(1, 1)]) == 0
print("   Ex. 17: x1x2 -> 2 psi^{1,2}, x2^2 -> 2 psi^{2,2}: %s" % ok17)
check('ex17', ok17)
# Ex. 18 / Lemma 6 / (4.11): [da2 da4] alpha = -a3/(8 psi^{3/2}) (pi omitted)
ok18 = sp.simplify(al[(1, 3)] / sp.pi - (-a3 / (8 * psi ** sp.Rational(3, 2)))) == 0
print("   Ex. 18: [da2 da4]alpha/pi = -a3/(8 psi^{3/2}): %s" % ok18)
check('ex18', ok18)
# (4.7) with the index typo corrected: alpha = pi^{n/2}/(2^{L+E}(L/2)! prod a psi^{(L+1)/2}) (sum_{j,k}(-1)^{j+k} psi^{j,k} d_j d_k)^{L/2} W
W = {Tb: P35[Tb] for Tb in P35}
dop = lambda f: sum((-1) ** (j + k) * dv[(min(j, k), max(j, k))] * sp.diff(f, X2[j], X2[k]) for j in range(2) for k in range(2))
pre47 = sp.pi / (2 ** (cap.L + cap.E) * 1 * a1*a2*a3*a4 * psi ** sp.Rational(3, 2))
ok47 = all(sp.simplify(pre47 * dop(W[k]) - al.get(k, 0)) == 0 for k in set(W) | set(al))
print("   (4.7) (indices j,k on both psi and derivatives) == alpha from the definition: %s" % ok47)
check('eq47', ok47)
# (4.5): 1/(L/2)! (1/4 A d d)^{L/2} = 1/(2^L (L/2)!) (A d d)^{L/2}
check('eq45', all(Fr(1, factorial(L // 2)) * Fr(1, 4) ** (L // 2) == Fr(1, 2 ** L * factorial(L // 2)) for L in range(2, 21, 2)))
# Theorem 1 on the cap: [dTbar]alpha = pi^{n/2}(-1)^n/(4^L (L/2)! psi^{(L+1)/2}) det I[T] sum_sigma psi^{e,f}...
de = {(e, f): dodgson(M, [e], [f]) for e in range(4) for f in range(4)}
def thm1(g, T, d, de, psi_):
    Tb = [e for e in range(g.E) if e not in T]
    s = 0
    for perm in itertools.permutations(Tb):
        s += sp.Mul(*[de[(perm[2*k], perm[2*k + 1])] for k in range(g.L // 2)])
    return (-1) ** g.n * d * s / (4 ** g.L * factorial(g.L // 2) * psi_ ** sp.Rational(g.L + 1, 2))
okT1 = all(sp.simplify(al.get(tuple(e for e in range(4) if e not in T), 0) / sp.pi - thm1(cap, T, d, de, psi)) == 0
           for T, d in trees)
print("   Theorem 1 (edge Dodgson) == alpha/pi on all 5 trees: %s" % okT1)
check('thm1_cap', okT1)

# (2.5)-(2.7): ds_e = -1/2 a_e^{-3/2} rho_e on the cap; Ex. 4/6 bubble (e1, e2: v1 -> v2, v_* = v2)
ok27 = True
for e, (t, h) in enumerate(cap.edges):
    xe = (X2[h - 1] if h < 3 else 0) - (X2[t - 1] if t < 3 else 0)
    s_e = xe / sp.sqrt(a[e])
    ds = {(e,): sp.diff(s_e, a[e])}
    for v in range(2):
        if sp.diff(s_e, X2[v]) != 0:
            ds[(4 + v,)] = sp.diff(s_e, X2[v])
    rho = {(e,): xe}
    for v in range(2):
        if cap.I()[e][v]:
            rho[(4 + v,)] = -2 * a[e] * cap.I()[e][v]
    ok27 &= all(sp.simplify(ds.get(k, 0) + rho.get(k, 0) / (2 * a[e] ** sp.Rational(3, 2))) == 0 for k in set(ds) | set(rho))
bub = G(2, [(1, 2), (1, 2)])
bP = pbar(bub, a[:2], (x1,))
ex6 = {(0, 1): x1**2, (1, 2): 2*x1*a1, (0, 2): -2*x1*a2}
ok6 = set(bP) == set(ex6) and all(sp.expand(bP[k] - ex6[k]) == 0 for k in bP)
alb_, _ = alpha_def(bub, a[:2])
print("   (2.6)/(2.7): ds_e = -a_e^{-3/2} rho_e / 2 (cap): %s; Ex. 6 bubble Pbar: %s; Ex. 8 alpha_bubble = 0: %s"
      % (ok27, ok6, alb_ == {}))
check('eq27', ok27 and ok6 and alb_ == {})

# ------------------------------------------------------------------ 2. K_{3,3} (L = 4), rational a
print("2. K_{3,3}, L = 4, random orientation and rational Schwinger parameters")
rng = random.Random(20261214)
K33 = [(u, w) for u in (1, 2, 3) for w in (4, 5, 6)]
K33 = [(u, w) if rng.random() < 0.5 else (w, u) for (u, w) in K33]
rng.shuffle(K33)
k33 = G(6, K33)
ar = [sp.Rational(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(9)]
alk, Pk = alpha_def(k33, ar)
Mk = Mmat(k33, ar)
psik = Mk.det(method='bareiss')
check('def5', psik == lap(k33, ar).det() * sp.Mul(*ar))
dek = {}
for e in range(9):
    for f in range(9):
        dek[(e, f)] = dodgson(Mk, [e], [f])
tk = spanning_trees(k33)
def thm1_check(g, al_, de_, psi_, trees_):
    """ratios alpha_def / Theorem 1 (printed) over all spanning trees"""
    r = set()
    for T, d in trees_:
        Tb = tuple(e for e in range(g.E) if e not in T)
        r.add(sp.simplify(al_.get(Tb, 0) / sp.pi ** sp.Rational(g.n, 2) / thm1(g, T, d, de_, psi_)))
    return r
rK = thm1_check(k33, alk, dek, psik, tk)
bit = G(4, [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4)])
ab_ = [sp.Rational(k + 2, k + 1) for k in range(5)]
alb, _ = alpha_def(bit, ab_)
Mb = Mmat(bit, ab_)
rB = thm1_check(bit, alb, {(e, f): dodgson(Mb, [e], [f]) for e in range(5) for f in range(5)}, Mb.det(), spanning_trees(bit))
print("   spanning trees %d; alpha(definition)/Theorem 1(printed) over all T: K33 (|V|-1 = 5) %s; bitriangle (|V|-1 = 3) %s;"
      " cap (|V|-1 = 2) {1}" % (len(tk), rK, rB))
print("   -> Theorem 1 holds with the factor (-1)^{|V|-1} removed; printed sign wrong for odd |V|-1")
check('thm1_corrected', rK == {-1} and rB == {-1} and len(tk) == 81)
# (4.1) with Lemma 3 signs on K33, and (4.7) as printed (no (-1)^{|E|} from the (-2)^{-|E|} of (2.9))
Xk = sp.symbols('x1:6')
Pkf = {k[:4]: v for k, v in Pk.items() if k[4:] == tuple(range(9, 14))}
W41 = {}
for T, d in tk:
    Tb = tuple(e for e in range(9) if e not in T)
    sg = (-1) ** (sum(e + 1 for e in Tb) - k33.L // 2) * d
    XT = sp.Mul(*[sum(k33.I()[e][v] * Xk[v] for v in range(5)) for e in Tb])
    W41[Tb] = sp.expand(W41.get(Tb, 0) + sg * XT * sp.Mul(*[-2 * ar[e] for e in T]))
ok41 = all(sp.expand(W41.get(k, 0) - Pkf.get(k, 0)) == 0 for k in set(W41) | set(Pkf))
dvk = {(i, j): dodgson(Mk, [9 + i], [9 + j]) for i in range(5) for j in range(5)}
dopk = lambda f: sum((-1) ** (j + k) * dvk[(j, k)] * sp.diff(f, Xk[j], Xk[k]) for j in range(5) for k in range(5))
pre47k = sp.pi ** sp.Rational(5, 2) / (2 ** (k33.L + k33.E) * 2 * sp.Mul(*ar) * psik ** sp.Rational(5, 2))
r47 = set()
for Tb in list(W41)[:12]:
    r47.add(sp.simplify(alk.get(Tb, 0) / (pre47k * dopk(dopk(W41[Tb])))))
print("   K33: (3.5)/(4.1) with Lemma 3 signs == P_Gamma: %s; alpha(definition)/(4.7 printed) on 12 trees: %s = (-1)^{|E|}"
      % (ok41, r47))
check('lemma3', ok41)
check('eq47_sign', r47 == {-1})
# (4.10) degree of Y_{T,s}: product of L/2 vertex Dodgson polynomials; homogeneity under a -> 2a
M2 = Mmat(k33, [2 * x for x in ar])
dps = (sp.log(M2.det(method='bareiss') / psik, 2), sp.log(dodgson(M2, [9], [10]) / dodgson(Mk, [9], [10]), 2))
print("   deg psi = %s (L = 4), deg psi^{v1,v2} = %s (L+1); Y_{T,s} degree (L+1)L/2 = %d; printed '(L+1)^{L/2}' = %d"
      % (dps[0], dps[1], 5 * 2, 5 ** 2))
check('deg', dps == (4, 5))
# Lemma 9 (Jacobi), Lemma 10, (B.4)/(5.6), Lemma 11, Lemma 12 on K_{3,3}
ok9 = ok10 = okB4 = True
for _ in range(6):
    A = sorted(rng.sample(range(9), 2)); B = sorted(rng.sample(range(9), 2))
    lhs = dodgson(Mk, A, B)
    rhs = (dek[(A[0], B[0])] * dek[(A[1], B[1])] - dek[(A[0], B[1])] * dek[(A[1], B[0])]) / psik
    ok9 &= (lhs == rhs)
def detI_minus(g, Aset):
    rows = [e for e in range(g.E) if e not in Aset]
    return sp.Matrix([g.I()[e] for e in rows]).det()
ok10c = True
for k in (1, 2, 3):
    for _ in range(5):
        AB = rng.sample(range(9), 2 * k)
        A, B = sorted(AB[:k]), sorted(AB[k:])
        rest = [e for e in range(9) if e not in A + B]
        s, sc = 0, 0
        for R in itertools.combinations(rest, k33.L - k):
            t = detI_minus(k33, set(R) | set(A)) * detI_minus(k33, set(R) | set(B)) * sp.Mul(*[ar[e] for e in R])
            s += t
            sc += (-1) ** sum(sum(1 for x in A if x < r) + sum(1 for x in B if x < r) for r in R) * t
        ok10 &= (dodgson(Mk, A, B) == s)
        ok10c &= (dodgson(Mk, A, B) == sc)
vals = set()
for _ in range(12):
    A = sorted(rng.sample(range(9), 4)); B = sorted(rng.sample(range(9), 4))
    lhs = dodgson(Mk, A, B)
    okB4 &= lhs == detI_minus(k33, set(A)) * detI_minus(k33, set(B))
    vals.add(lhs)
print("   Lemma 9 (|A|=|B|=2): %s; (B.4)/(5.6) (|A|=|B|=L): %s, values %s" % (ok9, okB4, sorted(vals)))
print("   Lemma 10 as printed (|A|=|B|=1,2,3): %s; with the extra sign (-1)^{sum_(r in R) #{a in A: a<r}+#{b in B: b<r}}: %s"
      % (ok10, ok10c))
check('lemma9', ok9); check('lemma10_printed_fails', not ok10); check('lemma10_corrected', ok10c)
check('B4', okB4 and vals <= {-1, 0, 1})
ok11 = True
for e, (t, h) in enumerate(k33.edges):
    for v in range(1, 6):
        lhs = 0
        if t != 6:
            lhs -= (-1) ** t * dodgson(Mk, [9 + t - 1], [9 + v - 1])
        if h != 6:
            lhs += (-1) ** h * dodgson(Mk, [9 + h - 1], [9 + v - 1])
        rhs = (-1) ** (e + 1 + 9) * ar[e] * dodgson(Mk, [e], [9 + v - 1])
        ok11 &= (lhs == rhs)
ok12 = True
def pv_(i, j):
    return 0 if 6 in (i, j) else (-1) ** (i + j) * dodgson(Mk, [9 + i - 1], [9 + j - 1])
for e1, e2 in itertools.permutations(range(9), 2):
    (v1, v2), (v3, v4) = k33.edges[e1], k33.edges[e2]
    lhs = pv_(v2, v4) - pv_(v1, v4) + pv_(v1, v3) - pv_(v2, v3)
    ok12 &= lhs == (-1) ** (e1 + e2 + 2 + 1) * ar[e1] * ar[e2] * dek[(e1, e2)]
print("   Lemma 11 (all e, v != v_*): %s; Lemma 12 (all ordered pairs e1 != e2): %s" % (ok11, ok12))
check('lemma11', ok11); check('lemma12', ok12)

# ------------------------------------------------------------------ 3. trees, Lemma 5.1-5.3
print("3. trees (3.6); Lemma 5.1-5.3 from the definition")
okt = True
for tr in ([(2, 1), (3, 2)], [(1, 4), (4, 2), (3, 4)], [(2, 1), (3, 1), (4, 3), (5, 3)]):
    g = G(len(tr) + 1, tr)
    at = [sp.Rational(rng.randint(1, 9), rng.randint(1, 4)) for _ in tr]
    alt, Pt = alpha_def(g, at)
    full = tuple(range(g.E, g.E + g.n))
    d = sp.Matrix(g.I()).det()
    okt &= sp.expand(Pt[full] - d * sp.Mul(*[-2 * x for x in at])) == 0
    okt &= set(alt) == {()} and sp.simplify((alt[()] / sp.pi ** sp.Rational(g.n, 2)) ** 2 - 1) == 0
print("   P_tree = det(I) prod(-2a_e) dx (sgn(E) of Lemma 3 at L=0), alpha_BG = +-pi^{(|V|-1)/2}: %s" % okt)
check('tree', okt)
# 5.1 disjoint union: no full-dx term
disj = G(5, [(2, 1), (1, 2), (4, 3), (3, 5)])
Pd = pbar(disj, [sp.Rational(k + 2, 3) for k in range(4)], sp.symbols('x1:5'))
ok51 = not any(k[len(k) - 4:] == tuple(range(4, 8)) for k in Pd)
print("   Lemma 5.1 (bubble disjoint from a path): full-dx part of Pbar = 0: %s" % ok51)
check('l51', ok51)
def relabel_alpha(al_, emap):
    out = {}
    for k, v in al_.items():
        kk = [emap[e] for e in k]
        inv = sum(1 for i in range(len(kk)) for j in range(i + 1, len(kk)) if kk[i] > kk[j])
        out[tuple(sorted(kk))] = (-1) ** inv * v
    return out
ac1 = [sp.Rational(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(4)]
ac2 = [sp.Rational(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(4)]
A1, _ = alpha_def(cap, ac1)
# cap2 on vertices 3,4,5 with v_*(cap2) = 3 (the joint vertex): edges (4->3),(5->3),(5->4),(5->4) relabelled
cap2 = G(3, [(2, 3), (1, 3), (1, 2), (1, 2)])      # vertices 1,2 free, 3 = joint
A2, _ = alpha_def(cap2, ac2)
join = G(5, [(2, 1), (5, 1), (5, 2), (5, 2), (4, 5), (3, 5), (3, 4), (3, 4)])   # joint vertex 5 = v_*
AJ, _ = alpha_def(join, ac1 + ac2)
prod = wedge(relabel_alpha(A1, {0: 0, 1: 1, 2: 2, 3: 3}), relabel_alpha(A2, {0: 4, 1: 5, 2: 6, 3: 7}))
ratios = {sp.simplify(AJ.get(k, 0) / prod[k]) for k in prod} | ({0} if set(AJ) - set(prod) else set())
print("   Lemma 5.2 (cap o_v cap, joint = v_*): alpha_Gamma / (alpha_1 ^ alpha_2) on all %d components: %s"
      % (len(prod), ratios))
check('l52', len(ratios) == 1 and list(ratios)[0] in (1, -1))
# 5.3 bridge e = (3 -> 6) between cap (1,2,3) and cap2 on (4,5,6), v_* = 6
bridge = G(6, [(2, 1), (3, 1), (3, 2), (3, 2), (5, 6), (4, 6), (4, 5), (4, 5), (3, 6)])
ratios3 = set()
for ae in (sp.Rational(7, 3), sp.Rational(2, 5)):
    AB_, _ = alpha_def(bridge, ac1 + ac2 + [ae])
    ratios3 |= {sp.simplify(AB_.get(k, 0) / prod[k]) for k in prod} | ({0} if set(AB_) - set(prod) else set())
print("   Lemma 5.3 (cap - e - cap), a_e = 7/3, 2/5: alpha_Gamma / (alpha_1 ^ alpha_2) = %s (printed: +-2 a_e)" % ratios3)
check('l53_corrected', len(ratios3) == 1 and sp.simplify(list(ratios3)[0] ** 2 - sp.pi) == 0)

# ------------------------------------------------------------------ 4. combinatorial statements
print("4. Ex. 16, (4.12), Lemma 7 remark, (5.4), Ex. 22")
Asym = sp.Matrix(4, 4, lambda i, j: sp.Symbol('A%d%d' % (min(i, j) + 1, max(i, j) + 1)))
xs = sp.symbols('y1:5')
op = lambda f: sum(Asym[i, j] * sp.diff(f, xs[i], xs[j]) for i in range(4) for j in range(4))
one = sp.expand(op(sp.Mul(*xs)))
Anon = sp.Matrix(4, 4, lambda i, j: sp.Symbol('B%d%d' % (i + 1, j + 1)))
opn = lambda f: sum(Anon[i, j] * sp.diff(f, xs[i], xs[j]) for i in range(4) for j in range(4))
n1 = len(sp.Add.make_args(sp.expand(opn(sp.Mul(*xs)))))
n2 = sum(sp.Poly(sp.expand(opn(opn(sp.Mul(*xs)))), *Anon).coeffs())
A_ = lambda i, j: sp.Symbol('A%d%d' % (i, j))
ok16 = sp.expand(op(one) - 8 * (A_(1, 2) * A_(3, 4) + A_(1, 3) * A_(2, 4) + A_(1, 4) * A_(2, 3))) == 0
print("   Ex. 16: (A d d)^2 x1x2x3x4 = 8(A12A34+A13A24+A14A23): %s; terms (non-symmetric A) after 1 step %d, after 2 steps (with multiplicity) %d"
      % (ok16, n1, n2))
check('ex16', ok16 and n1 == 12 and n2 == 24)
def matchings(s):
    if not s:
        return 1
    return sum(matchings(s[1:j] + s[j + 1:]) for j in range(1, len(s)))
cnt = [factorial(L) // (factorial(L // 2) * 2 ** (L // 2)) for L in range(2, 13, 2)]
okc = cnt == [1, 3, 15, 105, 945, 10395] and all(matchings(list(range(L))) == c for L, c in zip(range(2, 13, 2), cnt))
print("   (4.12): L!/((L/2)! 2^{L/2}) for L=2..12 = %s, = perfect matchings of L points: %s" % (cnt, okc))
check('c412', okc)
K5E = len(list(itertools.combinations(range(5), 2)))
print("   Lemma 7 remark: K_5 is 4-regular, |E| = %d, 2|V|-2 = %d -> 'r <= 4' fails at r = 4; r = 3, |V| >= 4: 3|V|/2 <= 2|V|-2: %s"
      % (K5E, 8, all(3 * V // 2 <= 2 * V - 2 for V in range(4, 200, 2))))
check('l7_counter', K5E > 8)
nV, n_ = sp.symbols('V n', positive=True)
Eq_ = (n_ * nV - n_ - 1) / (n_ - 1)
slack = sp.simplify((2 * nV - 2 - Eq_) * (n_ - 1))
okl = sp.expand(slack - ((n_ - 2) * nV - n_ + 3)) == 0 and all(((n - 2) * V - n + 3) >= 0 for n in range(2, 12) for V in range(2, 60))
print("   n-Laman: (2|V|-2-|E|)(n-1) = (n-2)|V|-n+3 >= 0 for n >= 2, |V| >= 2: %s" % okl)
check('l7_laman', okl)
def sgn_perm(w):
    return (-1) ** sum(1 for i in range(len(w)) for j in range(i + 1, len(w)) if w[i] > w[j])
ok54 = True
for _ in range(200):
    w = rng.sample(range(1, 9), 8); E1, E2 = w[:4], w[4:]
    # shuffle sign of (sorted E1) ^ (sorted E2) relative to dE, times reorder signs of E1, E2
    shuffle = sgn_perm(sorted(E1) + sorted(E2))
    ok54 &= shuffle * sgn_perm(E1) * sgn_perm(E2) == sgn_perm(E1 + E2)
ex22 = wedge({(1, 3): 1}, {(2, 4): 1}) == {(1, 2, 3, 4): -1}
print("   (5.4) on 200 random words: %s; Ex. 22 (da1da3)^(da2da4) = -dE: %s; C(2L,L) partitions L=2: %d"
      % (ok54, ex22, comb(4, 2)))
check('eq54', ok54 and ex22)
bad = [k for k, v in OK.items() if not v]
print("checks:", " ".join("%s=%s" % (k, v) for k, v in OK.items()))
print("RESULT BG 2408.03192: (2.6)/(2.7), Ex. 6-18, (3.5)/(3.6), Lemma 3, 5.1, 5.2, 6, 8, 9, 11, 12, (B.4), (4.5), (4.12), Ex. 16, "
      "(5.4), Ex. 22 reproduced; (4.7) needs (-1)^{|E|} and the index fix; Theorem 1 needs (-1)^{|V|-1} removed; "
      "Lemma 5.3 factor is +-sqrt(pi), not +-2a_e; Lemma 10 needs an R-dependent sign for |A|<L; "
      "Lemma 7 remark fails at r = 4 (K_5): %s" % ("PASS" if not bad else "FAIL " + ",".join(bad)))
