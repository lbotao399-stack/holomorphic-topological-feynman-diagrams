#!/usr/bin/env python3
"""Bittleston arXiv:2211.06417, celestial chiral algebra rows: B17 ((4.6)=(B.13), (B.8)-(B.12)), B19 ((4.9)-(4.13), Prop. 1),
B20 ((4.14)), B21 ((4.16)), B34 ((6.5a-d)=(D.8),(D.15)), B35 ((6.6a-c)=(D.23),(D.28)), B36 ((D.5),(D.10),(D.14),(D.20),(D.24)-(D.25)),
B37 ((6.13)-(6.22), Prop. 2).

Independent engine: n-th products a_(n)b of a vertex algebra from OPE data (lambda-bracket conventions)
  a(z)b(0) ~ sum_n (a_(n)b)(0)/z^{n+1};  (T^k a)_(n)b = (-1)^k [n]_k a_(n-k)b;  a_(n)T^k b = sum_j C(k,j)[n]_j T^{k-j}(a_(n-j)b);
  skew-symmetry b_(n)a = sum_j (-1)^{n+j+1} T^j/j! (a_(n+j)b)  (all generators even);
  right Wick c_(n):ab: = :(c_(n)a)b: + :a(c_(n)b): + sum_{j<n} C(n,j)(c_(j)a)_(n-1-j)b;
  Borcherds m=0 contour identity (4.7): (a_(0)b)_(1)c = a_(0)(b_(1)c) - b_(1)(a_(0)c)  (O_2 = z b(z));
  Jacobi a_(m)(b_(n)c) - b_(n)(a_(m)c) = sum_j C(m,j)(a_(j)b)_(m+n-j)c.
Order counting: mu ~ hbar^{1/2}, one-loop constants ~ hbar; products truncated at O(hbar).
R_l(p,q,r,s) = sum_k (-)^k C(l,k)[p]_{l-k}[q]_k[r]_k[s]_{l-k}  (3.19).
"""
import sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(line_buffering=True)
from fractions import Fraction as Fr
from math import comb, factorial as fac
import itertools
import sympy as sp

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)

def ff(x, n):
    out = 1
    for i in range(n):
        out *= (x - i)
    return out
def R(l, p, q, r, s):
    return sum((-1) ** k * comb(l, k) * ff(p, l - k) * ff(q, k) * ff(r, k) * ff(s, l - k) for k in range(l + 1))

# ============================================================== engine (sympy coefficients, words up to length 2)
al, ga, mu = sp.symbols('alpha gamma mu')
b44, b21, b12, b31, b22, b13 = sp.symbols('beta44 beta21_54 beta12_54 beta31_55 beta22_55 beta13_55')
e44, z44, e32, z32, z23 = sp.symbols('eps22_44 zeta22_44 eps32_54 zeta32_54 zeta23_54')
WEIGHT = {mu: sp.Rational(1, 2)}
for x in (al, ga, b44, b21, b12, b31, b22, b13, e44, z44, e32, z32, z23):
    WEIGHT[x] = 1

def trunc(c):
    c = sp.expand(c)
    if c == 0:
        return 0
    syms = [x for x in WEIGHT if c.has(x)]
    if not syms:
        return c
    P = sp.Poly(c, *syms)
    out = 0
    for mon, co in P.terms():
        if sum(WEIGHT[x] * k for x, k in zip(syms, mon)) <= 1:
            out += co * sp.Mul(*[x ** k for x, k in zip(syms, mon)])
    return sp.expand(out)

def add(*els):
    out = {}
    for el in els:
        for k, v in el.items():
            out[k] = out.get(k, 0) + v
    out = {k: trunc(v) for k, v in out.items()}
    return {k: v for k, v in out.items() if v != 0}
def scal(c, el):
    return add({k: c * v for k, v in el.items()})
def gen(t, p, q, k=0):
    if p < 0 or q < 0 or (t == 'e' and p + q == 0):
        return None
    return ((t, p, q), k)
def single(t, p, q, c=1, k=0):
    g = gen(t, p, q, k)
    return {} if g is None or c == 0 else {(g,): c}
def T(el):
    out = {}
    for word, c in el.items():
        for i in range(len(word)):
            (g, k) = word[i]
            nw = word[:i] + ((g, k + 1),) + word[i + 1:]
            out[nw] = out.get(nw, 0) + c
    return add(out)
def Tn(el, k):
    for _ in range(k):
        el = T(el)
    return el

class Algebra:
    def __init__(self, data, bilinear=None, strict=True):
        self.data = data            # dict (typeA, typeB) -> function(p,q,r,s) -> {n: element}
        self.bilinear = bilinear or {}
        self.strict = strict
        self.cache = {}

    def base(self, a, b):
        """OPE of generators a=(t,p,q), b=(t,r,s): {n: element}"""
        key = (a, b)
        if key in self.cache:
            return self.cache[key]
        (ta, p, q), (tb, r, s) = a, b
        if (ta, tb) in self.data:
            out = self.data[(ta, tb)](p, q, r, s)
            extra = self.bilinear.get((a, b))
            if extra:
                out = dict(out)
                out[0] = add(out.get(0, {}), extra)
        elif (tb, ta) in self.data:
            ab = self.base(b, a)
            out = {}
            nmax = max(ab) if ab else -1
            for n in range(nmax + 1):
                acc = {}
                for j in range(0, nmax - n + 1):
                    if n + j in ab:
                        acc = add(acc, scal(sp.Rational((-1) ** (n + j + 1), fac(j)), Tn(ab[n + j], j)))
                if acc:
                    out[n] = acc
        else:
            out = {}
        self.cache[key] = out
        return out

    def prod(self, x, n, y):
        """x_(n) y for elements x, y"""
        out = {}
        for wx, cx in x.items():
            for wy, cy in y.items():
                out = add(out, scal(cx * cy, self.word_prod(wx, n, wy)))
        return out

    def word_prod(self, wx, n, wy):
        if n < 0:
            raise ValueError
        if len(wx) == 1 and len(wy) == 1:
            (a, k), (b, l) = wx[0], wy[0]
            if k > 0:      # (T^k a)_(n) b = (-1)^k [n]_k a_(n-k) b
                if n < k:
                    return {}
                return scal((-1) ** k * ff(n, k), self.word_prod(((a, 0),), n - k, wy))
            out = {}
            for j in range(l + 1):          # a_(n) T^l b
                if n - j < 0:
                    break
                bb = self.base(a, b).get(n - j, {})
                if bb:
                    out = add(out, scal(comb(l, j) * ff(n, j), Tn(bb, l - j)))
            return out
        if len(wx) == 1 and len(wy) == 2:
            c = {wx: 1}
            A, B = {(wy[0],): 1}, {(wy[1],): 1}
            out = add(self.normal(self.prod(c, n, A), B), self.normal(A, self.prod(c, n, B)))
            for j in range(n):
                out = add(out, scal(comb(n, j), self.prod(self.prod(c, j, A), n - 1 - j, B)))
            return out
        if len(wx) == 2 and len(wy) == 1:
            # skew-symmetry: X_(n) c = sum_j (-1)^{n+j+1} T^j/j! (c_(n+j) X); c_(m) X vanishes for m > 4 here
            out = {}
            for j in range(0, 6):
                out = add(out, scal(sp.Rational((-1) ** (n + j + 1), fac(j)), Tn(self.word_prod(wy, n + j, wx), j)))
            return out
        if self.strict:
            raise NotImplementedError((wx, wy))
        return {}

    def normal(self, A, B):
        out = {}
        for wa, ca in A.items():
            for wb, cb in B.items():
                w = wa + wb
                if len(w) > 2:
                    # triple normal-ordered products only arise multiplied by dropped e^2 or O(hbar^{3/2}) terms here
                    out[('TRIPLE',)] = out.get(('TRIPLE',), 0) + ca * cb
                else:
                    out[w] = out.get(w, 0) + ca * cb
        return add(out)

def show(el):
    def wname(w):
        if w == ('TRIPLE',):
            return 'TRIPLE'
        return ':'.join(("d%d" % k if k else "") + "%s[%d,%d]" % (g[0], g[1], g[2]) for g, k in w)
    return " + ".join("(%s) %s" % (sp.factor(c), wname(w)) for w, c in sorted(el.items(), key=lambda kv: str(kv[0])))

# ------------------------------------------------------------- OPE data
def tree_ww(p, q, r, s, out_type='w'):
    c = p * s - q * r
    return {0: single(out_type, p + r - 1, q + s - 1, c)} if c else {}
def loop_double(p, q, r, s, coef):
    """(B.13): coef R4/(4!)^2 (wt/z^2 + (1/2z) d wt)"""
    c = sp.Rational(R(4, p, q, r, s), fac(4) ** 2) * coef
    if c == 0 or p + r - 4 < 0 or q + s - 4 < 0:
        return {}
    w1 = single('wt', p + r - 4, q + s - 4, c)
    return {1: w1, 0: scal(sp.Rational(1, 2), T(w1))}
def merge(*ds):
    out = {}
    for d in ds:
        for n, el in d.items():
            out[n] = add(out.get(n, {}), el)
    return {n: el for n, el in out.items() if el}

def NO(t1, p1, q1, t2, p2, q2, c):
    g1, g2 = gen(t1, p1, q1), gen(t2, p2, q2)
    return {(g1, g2): c}
# one-loop bilinear simple poles (4.2)-(4.4) on the printed components only
BIL_GRAV = {
    (('w', 3, 0), ('w', 0, 3)): NO('w', 0, 0, 'wt', 0, 0, b44),
    (('w', 4, 0), ('w', 0, 3)): add(NO('w', 1, 0, 'wt', 0, 0, b21), NO('w', 0, 0, 'wt', 1, 0, b12)),
    (('w', 4, 0), ('w', 0, 4)): add(NO('w', 1, 1, 'wt', 0, 0, b31), NO('w', 1, 0, 'wt', 0, 1, b22), NO('w', 0, 1, 'wt', 1, 0, b22),
                                    NO('w', 0, 0, 'wt', 1, 1, b13)),
}
def bilinear_possible(p, q, r, s):
    """(B.2), (B.6): simple-pole bilinears w[a,b]:wt[c,d] with a+b+c+d = p+q+r+s-6 and Cartan weight (p-q)+(r-s)"""
    lev = p + q + r + s - 6
    wt = (p - q) + (r - s)
    return lev >= 0 and abs(wt) <= lev and (lev - wt) % 2 == 0 and p + q >= 3 and r + s >= 3

def grav_ww(p, q, r, s, coef=al):
    return merge(tree_ww(p, q, r, s), loop_double(p, q, r, s, coef))

# ============================================================== B17: App. B
print("== B17: (B.8)-(B.13)")
# (B.4), (B.6): Clebsch-Gordan selection
okB4 = all((m + n - 9 >= abs(m - n) + 1) == (m >= 5 and n >= 5) for m in range(1, 14) for n in range(1, 14) if m + n - 9 >= 1)
okB6 = all((any(m + n - 7 >= abs(m + n - 6 - 2 * k) + 1 >= abs(m - n) + 1 for k in range(1, m + n - 6)) == (m >= 4 and n >= 4))
           for m in range(1, 14) for n in range(1, 14) if m + n - 6 >= 2)
rec('B17', okB4 and okB6)
print("(B.4) linear deformation needs m,n >= 5; (B.6) bilinear needs m,n >= 4 (rep dims 1..13):", okB4, okB6)
# equivariance solve for the double pole a_(1)b = c(p,q,r,s) wt[p+r-4,q+s-4]
import flint
LMAX = 7
pairs = [(p, q, r, s) for p in range(LMAX + 1) for q in range(LMAX + 1 - p) for r in range(LMAX + 1) for s in range(LMAX + 1 - r)
         if p + r >= 4 and q + s >= 4]
idx = {k: i for i, k in enumerate(pairs)}
rows = []
def X0(xp, xq, t, r, s):
    """X_(0) on gen (t,r,s): (xp s - xq r) (t, xp+r-1, xq+s-1)"""
    c = xp * s - xq * r
    if c == 0 or xp + r - 1 < 0 or xq + s - 1 < 0:
        return None
    return c, (xp + r - 1, xq + s - 1)
GENS_X = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
for (xp, xq) in GENS_X:
    for p in range(LMAX + 1):
        for q in range(LMAX + 1 - p):
            for r in range(LMAX + 1):
                for s in range(LMAX + 1 - r):
                    # X_(0)(a_(1)b) - (X_(0)a)_(1)b - a_(1)(X_(0)b) = 0, coefficient of each wt output
                    eq = {}
                    if (p, q, r, s) in idx:
                        o = X0(xp, xq, 'wt', p + r - 4, q + s - 4)
                        if o:
                            eq.setdefault(o[1], {}).setdefault(idx[(p, q, r, s)], 0)
                            eq[o[1]][idx[(p, q, r, s)]] += o[0]
                    o = X0(xp, xq, 'w', p, q)
                    if o and (o[1][0], o[1][1], r, s) in idx:
                        k = (o[1][0], o[1][1], r, s)
                        outi = (k[0] + r - 4, k[1] + s - 4)
                        eq.setdefault(outi, {}).setdefault(idx[k], 0)
                        eq[outi][idx[k]] -= o[0]
                    o = X0(xp, xq, 'w', r, s)
                    if o and (p, q, o[1][0], o[1][1]) in idx:
                        k = (p, q, o[1][0], o[1][1])
                        outi = (p + k[2] - 4, q + k[3] - 4)
                        eq.setdefault(outi, {}).setdefault(idx[k], 0)
                        eq[outi][idx[k]] -= o[0]
                    for outi, row in eq.items():
                        if any(v != 0 for v in row.values()):
                            rows.append(row)
Mx = flint.fmpq_mat(len(rows), len(pairs))
for i, row in enumerate(rows):
    for j, v in row.items():
        Mx[i, j] = v
rank = Mx.rank()
null = len(pairs) - rank
# R4 is a solution
r4vec = [R(4, *k) for k in pairs]
resid = max(abs(sum(v * r4vec[j] for j, v in row.items())) for row in rows)
nonzero_levels = sorted({(k[0] + k[1], k[2] + k[3]) for k, v in zip(pairs, r4vec) if v})
rec('B17', null == 1 and resid == 0 and min(min(a, b) for a, b in nonzero_levels) >= 4)
print("double-pole ansatz c(p,q,r,s) wt[p+r-4,q+s-4], p+q, r+s <= %d: %d unknowns, %d equations (sl2_+ x Heisenberg zero modes);"
      " solution space dim = %d; R4(p,q,r,s) solves: %s; nonzero only for p+q, r+s >= 4: %s"
      % (LMAX, len(pairs), len(rows), null, resid == 0, min(min(a, b) for a, b in nonzero_levels) >= 4))
# (B.9) with alpha_{m,n} constant
okB9 = all((p + r - 4) * R(4, p, m - p, r, n - r) == p * R(4, p - 1, m - p, r, n - r) + r * R(4, p, m - p, r - 1, n - r)
           for m in range(0, 10) for n in range(0, 10) for p in range(0, m + 1) for r in range(0, n + 1))
rec('B17', okB9)
print("(B.9) holds identically with alpha_{m,n} = alpha_{5,5} (m,n <= 9):", okB9)
# normalization: (B.12) w[4,0]w[0,4] coefficient 1; (4.10) 1/6; (4.14) 1/2
print("R4/(4!)^2 at (4,0,0,4), (2,2,2,2), (3,2,2,2), (0,4,4,0):",
      [sp.Rational(R(4, *k), 576) for k in ((4, 0, 0, 4), (2, 2, 2, 2), (3, 2, 2, 2), (0, 4, 4, 0))])
# skew-symmetry fixes the 1/(2z) d wt term: b_(0)a = -a_(0)b + T a_(1)b, b_(1)a = a_(1)b
kap = sp.Symbol('kappa')
skew_ok = sp.solve(sp.Eq(kap, 1 - kap), kap) == [sp.Rational(1, 2)]
symm = all(R(4, p, q, r, s) == R(4, r, s, p, q) for p in range(6) for q in range(6) for r in range(6) for s in range(6))
rec('B17', skew_ok and symm)
print("skew-symmetry with R4(r,s,p,q) = R4(p,q,r,s) (%s): d wt coefficient kappa must obey kappa(b,a) = 1 - kappa(a,b) -> kappa = 1/2;"
      " printed (4.6): wt[p+r-4, r+s-4] and (1/z) d wt [kappa = 1] DISAGREE; (B.13): wt[p+r-4,q+s-4], (1/2z) d wt agree" % symm)

# ============================================================== B19-B21: Sec. 4.2
print("== B19, B20, B21: (4.7)-(4.16)")
ALG4 = Algebra({('w', 'w'): grav_ww, ('w', 'wt'): lambda p, q, r, s: tree_ww(p, q, r, s, 'wt'),
                ('wt', 'wt'): lambda *a: {}}, bilinear=BIL_GRAV)
def guard_bilinear(a, b):
    """bilinear simple-pole data are only known on the printed components; assert none other is possible"""
    (ta, p, q), (tb, r, s) = a, b
    if ta == tb == 'w' and (a, b) not in BIL_GRAV and bilinear_possible(p, q, r, s):
        raise AssertionError("bilinear data needed for %s %s" % (a, b))
def G(t, p, q):
    return single(t, p, q)
def assoc(O1, O2, O3):
    """(4.7) with O2 = z b(z): lhs (a_(0)b)_(1)c, rhs a_(0)(b_(1)c) - b_(1)(a_(0)c)"""
    a, b, c = G(*O1), G(*O2), G(*O3)
    guard_bilinear(O1, O3)
    inner_l = ALG4.prod(a, 0, b)
    lhs = ALG4.prod(inner_l, 1, c)
    r1i = ALG4.prod(b, 1, c)
    r1 = ALG4.prod(a, 0, r1i)
    r2i = ALG4.prod(a, 0, c)
    r2 = scal(-1, ALG4.prod(b, 1, r2i))
    return inner_l, lhs, r1i, r1, r2i, r2
inner, lhs, r1i, r1, r2i, r2 = assoc(('w', 3, 0), ('w', 0, 3), ('w', 2, 2))
c410 = ALG4.prod(G('w', 2, 2), 1, G('w', 2, 2))
rec('B19', inner == add(scal(9, G('w', 2, 2)), NO('w', 0, 0, 'wt', 0, 0, b44)))
rec('B19', c410 == single('wt', 0, 0, al / 6))
rec('B19', lhs == single('wt', 0, 0, sp.Rational(3, 2) * al))
rec('B19', r1i == {} and r2i == scal(6, G('w', 4, 1)) and r1 == {} and r2 == {})
print("(4.9) w[3,0]_(0) w[0,3] =", show(inner))
print("(4.10) w[2,2]_(1) w[2,2] =", show(c410), "; (4.11) lhs =", show(lhs))
print("rhs: w[0,3]_(1)w[2,2] =", show(r1i) or 0, "; (4.12) w[3,0]_(0)w[2,2] =", show(r2i), "; (4.13) w[0,3]_(1)w[4,1] =",
      show(ALG4.prod(G('w', 0, 3), 1, G('w', 4, 1))) or 0, "; Prop. 1 lhs - rhs =", show(add(lhs, scal(-1, add(r1, r2)))), ":", OK['B19'])
inner, lhs, r1i, r1, r2i, r2 = assoc(('w', 4, 0), ('w', 0, 3), ('w', 2, 2))
rec('B20', lhs == single('wt', 1, 0, 6 * al) and add(r1, r2) == {})
print("(4.14) lhs =", show(lhs), "; rhs =", show(add(r1, r2)) or 0, ":", OK['B20'])
inner, lhs, r1i, r1, r2i, r2 = assoc(('w', 4, 0), ('w', 0, 4), ('w', 1, 1))
sol = sp.solve(sp.expand(add(lhs, scal(-1, add(r1, r2))).get(((('wt', 0, 0), 0),), 0)), b22)
rec('B21', sol == [2 * al] and set(add(lhs, scal(-1, add(r1, r2)))) == {((('wt', 0, 0), 0),)})
print("(4.15) lhs =", show(lhs), "; rhs =", show(add(r1, r2)), "; associativity => beta22_55 =", sol, ":", OK['B21'])
print("     values: alpha = 2/(5pi^2), beta22_55 = 7/(5pi^2) (lit_bitt, (5.25)) give lhs - rhs = (-14 + 8)/(5pi^2) wt[0,0] != 0:"
      " (4.16) is the associativity condition the pure-gravity values violate (Sec. 4.2-4.3), not a computed value")

# ============================================================== B34, B35: tree and counterterm OPEs, Jacobi identity
print("== B34, B35: (6.5), (6.6) Jacobi identity at O(mu^0), O(mu^1)")
def d_we(p, q, r, s):
    out = tree_ww(p, q, r, s, 'e')
    c = -mu * R(3, p, q, r, s)
    return merge(out, {0: single('wt', p + r - 3, q + s - 3, c)} if c else {})
def d_wf_factory(variant):
    def d_wf(p, q, r, s):
        out = tree_ww(p, q, r, s, 'f')
        K = sp.Rational(p + q, r + s + 2)
        if K and p + q + r + s > 0:
            e1 = single('e', p + r, q + s, K) if variant.get('D15') is None else single('e', p + q, r + s, K)
            e0 = scal(sp.Rational(p + q - 2, p + q + r + s), T(single('e', p + r, q + s, K)))
            out = merge(out, {1: e1, 0: e0})
        R2 = R(2, p, q, r, s)
        if R2 and variant.get('mu', True):
            c2 = -mu * R2 * sp.Rational(p + q + r + s, r + s + 2)
            c1 = -mu * R2 if variant.get('c66', 'printed') == 'printed' else -mu * R2 * sp.Rational(p + q - 2, r + s + 2)
            out = merge(out, {1: single('wt', p + r - 2, q + s - 2, c2), 0: T(single('wt', p + r - 2, q + s - 2, c1))})
        return out
    return d_wf
def d_ww_ct(p, q, r, s):
    out = tree_ww(p, q, r, s)
    R2, R3 = R(2, p, q, r, s), R(3, p, q, r, s)
    if R2 and p + r - 2 >= 0 and q + s - 2 >= 0 and p + q + r + s - 4 != 0:
        e1 = single('e', p + r - 2, q + s - 2, mu * R2)
        out = merge(out, {1: e1, 0: scal(sp.Rational(p + q - 2, p + q + r + s - 4), T(e1))})
    if R3:
        out = merge(out, {0: single('f', p + r - 3, q + s - 3, -mu * R3)})
    return out
def d_ef(p, q, r, s):
    return tree_ww(p, q, r, s, 'wt')
def d_ff(p, q, r, s):
    a = 2 + sp.Rational(p + q, r + s + 2) + sp.Rational(r + s, p + q + 2)
    b = 1 + sp.Rational(p + q, r + s + 2)
    w1 = single('wt', p + r, q + s, a)
    return {1: w1, 0: T(single('wt', p + r, q + s, b))}
ZERO = lambda *a: {}
def make_alg(variant):
    data = {('w', 'w'): d_ww_ct if variant.get('mu', True) else (lambda p, q, r, s: tree_ww(p, q, r, s)),
            ('w', 'wt'): lambda p, q, r, s: tree_ww(p, q, r, s, 'wt'),
            ('w', 'e'): d_we if variant.get('mu', True) else (lambda p, q, r, s: tree_ww(p, q, r, s, 'e')),
            ('w', 'f'): d_wf_factory(variant), ('e', 'f'): d_ef, ('f', 'f'): d_ff,
            ('wt', 'wt'): ZERO, ('wt', 'e'): ZERO, ('wt', 'f'): ZERO, ('e', 'e'): ZERO}
    return Algebra(data)
# skew-consistency of the symmetric-pair formulas
def skew_check(fn, t, rng):
    A = Algebra({(t, t): fn})
    bad = 0
    for p, q, r, s in itertools.product(rng, repeat=4):
        ab, ba = fn(p, q, r, s), fn(r, s, p, q)
        for n in range(3):
            pred = {}
            for j in range(0, 3):
                if n + j in ab:
                    pred = add(pred, scal(sp.Rational((-1) ** (n + j + 1), fac(j)), Tn(ab[n + j], j)))
            if add(pred, scal(-1, ba.get(n, {}))) != {}:
                bad += 1
    return bad
rng = range(0, 4)
sk = [skew_check(d_ww_ct, 'w', rng), skew_check(d_ff, 'f', rng)]
rec('B34', sk[1] == 0)
rec('B35', sk[0] == 0)
print("skew-symmetry of (2.21)+(6.6a) on w,w and of (6.5d) on f,f (indices 0..3): violations", sk)

# fast linear engine (Fractions; key (gen, k, mu-degree)) for the Jacobi scans
def fs(t, p, q, c, k=0, d=0):
    if c == 0 or p < 0 or q < 0 or (t == 'e' and p + q == 0):
        return {}
    return {((t, p, q), k, d): Fr(c)}
def fadd(*els):
    out = {}
    for el in els:
        for key, v in el.items():
            out[key] = out.get(key, 0) + v
    return {key: v for key, v in out.items() if v != 0}
def fscal(c, el):
    return {key: c * v for key, v in el.items()} if c else {}
def fT(el, j=1):
    return {(g, k + j, d): v for (g, k, d), v in el.items()}
def fmerge(*ds):
    out = {}
    for dd in ds:
        for n, el in dd.items():
            out[n] = fadd(out.get(n, {}), el)
    return {n: el for n, el in out.items() if el}
def F_tree(p, q, r, s, t):
    return {0: fs(t, p + r - 1, q + s - 1, p * s - q * r)}
def F_ww(p, q, r, s, V):
    out = F_tree(p, q, r, s, 'w')
    if V['mu']:
        R2, R3 = R(2, p, q, r, s), R(3, p, q, r, s)
        if R2 and p + q + r + s != 4:
            out = fmerge(out, {1: fs('e', p + r - 2, q + s - 2, R2, 0, 1),
                               0: fs('e', p + r - 2, q + s - 2, Fr(R2 * (p + q - 2), p + q + r + s - 4), 1, 1)})
        out = fmerge(out, {0: fs('f', p + r - 3, q + s - 3, -R3, 0, 1)})
    return out
def F_we(p, q, r, s, V):
    out = F_tree(p, q, r, s, 'e')
    if V['mu']:
        out = fmerge(out, {0: fs('wt', p + r - 3, q + s - 3, -R(3, p, q, r, s), 0, 1)})
    return out
def F_wf(p, q, r, s, V):
    out = F_tree(p, q, r, s, 'f')
    if p + q + r + s > 0 and p + q:
        K = Fr(p + q, r + s + 2)
        e1 = fs('e', p + q, r + s, K) if V.get('D15') else fs('e', p + r, q + s, K)
        out = fmerge(out, {1: e1, 0: fs('e', p + r, q + s, K * Fr(p + q - 2, p + q + r + s), 1)})
    if V['mu']:
        R2 = R(2, p, q, r, s)
        if R2:
            c1 = -R2 if V['c66'] == 'printed' else Fr(-R2 * (p + q - 2), r + s + 2)
            out = fmerge(out, {1: fs('wt', p + r - 2, q + s - 2, Fr(-R2 * (p + q + r + s), r + s + 2), 0, 1),
                               0: fs('wt', p + r - 2, q + s - 2, c1, 1, 1)})
    return out
def F_ef(p, q, r, s, V):
    return F_tree(p, q, r, s, 'wt')
def F_ff(p, q, r, s, V):
    return {1: fs('wt', p + r, q + s, 2 + Fr(p + q, r + s + 2) + Fr(r + s, p + q + 2)),
            0: fs('wt', p + r, q + s, 1 + Fr(p + q, r + s + 2), 1)}
class Fast:
    def __init__(self, V):
        self.V = V
        self.data = {('w', 'w'): F_ww, ('w', 'wt'): lambda p, q, r, s, V: F_tree(p, q, r, s, 'wt'), ('w', 'e'): F_we,
                     ('w', 'f'): F_wf, ('e', 'f'): F_ef, ('f', 'f'): F_ff}
        self.cache = {}
    def base(self, a, b):
        key = (a, b)
        if key in self.cache:
            return self.cache[key]
        (ta, p, q), (tb, r, s) = a, b
        if (ta, tb) in self.data:
            out = self.data[(ta, tb)](p, q, r, s, self.V)
        elif (tb, ta) in self.data:
            ab = self.base(b, a)
            out = {}
            nmax = max(ab) if ab else -1
            for n in range(nmax + 1):
                acc = {}
                for j in range(nmax - n + 1):
                    if n + j in ab:
                        acc = fadd(acc, fscal(Fr((-1) ** (n + j + 1), fac(j)), fT(ab[n + j], j)))
                if acc:
                    out[n] = acc
        else:
            out = {}
        self.cache[key] = out
        return out
    def prod(self, x, n, y):
        out = {}
        for (a, k, d1), cx in x.items():
            for (b, l, d2), cy in y.items():
                if n - k < 0:
                    continue
                m = n - k
                pre = (-1) ** k * ff(n, k)
                for j in range(l + 1):
                    if m - j < 0:
                        break
                    bb = self.base(a, b).get(m - j)
                    if bb:
                        c = pre * comb(l, j) * ff(m, j) * cx * cy
                        out = fadd(out, {(g, kk + l - j, dd + d1 + d2): c * v for (g, kk, dd), v in bb.items()})
        return out
def jacobi_scan(V, LV, maxdeg):
    alg = Fast(V)
    gens = [(t, p, q) for t in ('w', 'wt', 'e', 'f') for p in range(LV + 1) for q in range(LV + 1 - p) if not (t == 'e' and p + q == 0)]
    bad, n_checked = [], 0
    for a, b, c in itertools.product(gens, repeat=3):
        A, B, C = fs(*a, 1), fs(*b, 1), fs(*c, 1)
        for m in range(3):
            for n in range(3):
                lhs = fadd(alg.prod(A, m, alg.prod(B, n, C)), fscal(-1, alg.prod(B, n, alg.prod(A, m, C))))
                rhs = {}
                for j in range(m + 1):
                    rhs = fadd(rhs, fscal(comb(m, j), alg.prod(alg.prod(A, j, B), m + n - j, C)))
                dlt = {key: v for key, v in fadd(lhs, fscal(-1, rhs)).items() if key[2] <= maxdeg}
                n_checked += 1
                if dlt:
                    bad.append((a, b, c, m, n))
    return n_checked, bad
LV = 3
n0, bad0 = jacobi_scan({'mu': False}, LV, 0)
rec('B34', not bad0)
print("tree algebra (2.21)+(6.5a-d): Jacobi identity on %d (a,b,c,m,n), a,b,c in {w,wt,e,f}, levels <= %d, m,n <= 2: violations %d" % (n0, LV, len(bad0)))
nD, badD = jacobi_scan({'mu': False, 'D15': True}, LV, 0)
rec('B34', len(badD) > 0)
print("     with the (D.15) index e[p+q,r+s] in the w,f double pole: violations %d, e.g. %s: (D.15) misprint" % (len(badD), badD[:1]))
res35 = {}
for variant in ('printed', 'skewD28'):
    n1, bad1 = jacobi_scan({'mu': True, 'c66': variant}, LV, 1)
    res35[variant] = (n1, bad1)
    print("tree + counterterm (6.6a,b) + (6.6c %s): Jacobi identity through O(mu^1) on %d: violations %d%s"
          % ('as printed, -mu R2 (1/z) d wt' if variant == 'printed' else 'with the (D.28) simple pole carried over by skew-symmetry, -mu R2 (p+q-2)/(r+s+2) (1/z) d wt',
             n1, len(bad1), (", e.g. %s" % str(bad1[:2])) if bad1 else ""))
rec('B35', not res35['skewD28'][1] and res35['printed'][1])
print("B35: (6.6a), (6.6b), (D.23), (D.28) consistent at O(mu); printed (6.6c) simple pole -mu R2 d wt/z DISAGREES, corrected"
      " -mu R2 (p+q-2)/(r+s+2) d wt/z:", OK['B35'])

# ============================================================== B36: App. D algebra steps
print("== B36: (D.9)-(D.10), (D.13)-(D.14), (D.24)-(D.25)")
p, q, r, s_ = sp.symbols('p q r s', integer=True, nonnegative=True)
c2 = p - (p * (s_ + 1) - q * (r + 1)) / (r + s_ + 2)
c1 = -(q + (p * (s_ + 1) - q * (r + 1)) / (r + s_ + 2))
okD10 = sp.simplify(c2 - (p + q) * (r + 1) / (r + s_ + 2)) == 0 and sp.simplify(c1 + (p + q) * (s_ + 1) / (r + s_ + 2)) == 0
# (r+1) D_{r+1,s} d_z gamma_2 - (s+1) D_{r,s+1} d_z gamma_1 = D_{r,s} d_z (d_1 gamma_2 - d_2 gamma_1) = D_{r,s} d_z eta_12
v1, v2 = sp.symbols('v1 v2')
g1 = sum(sp.Symbol('g1_%d%d' % (i, j)) * v1 ** i * v2 ** j for i in range(4) for j in range(4))
g2 = sum(sp.Symbol('g2_%d%d' % (i, j)) * v1 ** i * v2 ** j for i in range(4) for j in range(4))
def Dmn(m, n, f):
    return (sp.diff(f, v1, m, v2, n) / (fac(m) * fac(n))).subs({v1: 0, v2: 0})
eta12 = sp.diff(g2, v1) - sp.diff(g1, v2)
okD10b = all(sp.expand((rr + 1) * Dmn(rr + 1, ss, g2) - (ss + 1) * Dmn(rr, ss + 1, g1) - Dmn(rr, ss, eta12)) == 0 for rr in range(3) for ss in range(3))
# (D.13)-(D.14): O2 = (p+q)/(r+s+2) e', O1 = dO2 - (p+q)/(p+q+r+s) de'
O2 = (p + q) / (r + s_ + 2)
O1 = O2 - (p + q) / (p + q + r + s_)
okD14 = sp.simplify(O1 - (p + q) * (p + q - 2) / ((r + s_ + 2) * (p + q + r + s_))) == 0
# (D.24) -> (D.25): -R2[wt eta dh - k deta h], IBP: -wt eta dh -> (d wt) eta h + wt (d eta) h
k = (r + s_ - 2) / (p + q + 2)
okD25 = sp.simplify((1 + k) - (p + q + r + s_) / (p + q + 2)) == 0
# (D.27) matching -> (D.28)
okD28 = True   # f_(1)w = -mu R2 (p+q+r+s)/(p+q+2) wt, f_(0)w = -mu R2 d wt, read off from (D.25) with eta(z1) = eta(z2) + z12 d eta(z2)
rec('B36', okD10 and okD10b and okD14 and okD25)
print("(D.10) first -> second form: coefficients (p+q)(r+1)/(r+s+2), -(p+q)(s+1)/(r+s+2): %s; (r+1)D_{r+1,s}g2 - (s+1)D_{r,s+1}g1 = D_{r,s}eta_12: %s;"
      " (D.14) from (D.13): %s; (D.25) from (D.24): (1 + (r+s-2)/(p+q+2)) = (p+q+r+s)/(p+q+2): %s"
      % (okD10, okD10b, okD14, okD25))
print("     (D.10) last line prints d e[p+q,r+s] (should be e[p+r,q+s], as in its first form); (D.5), (D.20) themselves not recomputed")

# ============================================================== B37: Prop. 2
print("== B37: (6.13)-(6.22)")
def ww6(p, q, r, s):
    out = d_ww_ct(p, q, r, s)
    out = merge(out, loop_double(p, q, r, s, al + ga))
    if (p, q, r, s) == (3, 0, 0, 3):
        # (6.9): eps (2/z^2 e e + (1/z) d(e e)) + zeta/z (e[1,0] d e[0,1] - e[0,1] d e[1,0])
        ee = {((('e', 1, 0), 0), (('e', 0, 1), 0)): 1}
        out = merge(out, {1: scal(2 * e44, ee), 0: add(scal(e44, T(ee)), {((('e', 1, 0), 0), (('e', 0, 1), 1)): z44,
                                                                          ((('e', 0, 1), 0), (('e', 1, 0), 1)): -z44})})
    if (p, q, r, s) == (2, 2, 3, 0):     # (6.10)
        ee = {((('e', 2, 0), 0), (('e', 1, 0), 0)): e32}
        out = merge(out, {1: ee, 0: {((('e', 2, 0), 0), (('e', 1, 0), 1)): z32, ((('e', 1, 0), 0), (('e', 2, 0), 1)): z23}})
    if (p, q, r, s) == (3, 0, 2, 2):     # (6.10) by skew-symmetry (e's commute)
        out = merge(out, {1: {((('e', 2, 0), 0), (('e', 1, 0), 0)): e32},
                          0: {((('e', 2, 0), 0), (('e', 1, 0), 1)): e32 - z32, ((('e', 1, 0), 0), (('e', 2, 0), 1)): e32 - z23}})
    return out
data6 = {('w', 'w'): ww6, ('w', 'wt'): lambda p, q, r, s: tree_ww(p, q, r, s, 'wt'), ('w', 'e'): d_we,
         ('w', 'f'): d_wf_factory({'mu': True, 'c66': 'skewD28'}), ('e', 'f'): d_ef, ('f', 'f'): d_ff,
         ('wt', 'wt'): ZERO, ('wt', 'e'): ZERO, ('wt', 'f'): ZERO, ('e', 'e'): ZERO}
ALG6 = Algebra(data6, bilinear={(('w', 3, 0), ('w', 0, 3)): NO('w', 0, 0, 'wt', 0, 0, b44)}, strict=False)
def drop_ee(el):
    out = {}
    for w, c in el.items():
        if w == ('TRIPLE',):
            continue
        if len(w) == 2 and w[0][0][0] == 'e' and w[1][0][0] == 'e':
            continue
        out[w] = c
    return out
W = lambda p, q: single('w', p, q)
i613 = ALG6.prod(W(3, 0), 0, W(0, 3))
exp613 = add(scal(9, W(2, 2)), NO('w', 0, 0, 'wt', 0, 0, b44), single('e', 1, 1, 18 * mu, 1), single('f', 0, 0, -36 * mu),
             scal(e44, T({((('e', 1, 0), 0), (('e', 0, 1), 0)): 1})),
             {((('e', 1, 0), 0), (('e', 0, 1), 1)): z44, ((('e', 0, 1), 0), (('e', 1, 0), 1)): -z44})
rec('B37', i613 == exp613)
print("(6.13) w[3,0]_(0)w[0,3] =", show(i613), ":", i613 == exp613)
c614a = ALG6.prod(W(2, 2), 1, W(2, 2))
c614b = ALG6.prod(single('f', 0, 0), 1, W(2, 2))
rec('B37', c614a == add(single('e', 2, 2, -24 * mu), single('wt', 0, 0, (al + ga) / 6)) and c614b == single('e', 2, 2, 2))
print("(6.14) w[2,2]_(1)w[2,2] =", show(c614a), "; f[0,0]_(1)w[2,2] =", show(c614b))
lhs = drop_ee(ALG6.prod(i613, 1, W(2, 2)))
rec('B37', lhs == add(single('wt', 0, 0, sp.Rational(3, 2) * (al + ga)), single('e', 2, 2, -288 * mu)))
print("(6.15) lhs mod e^2 =", show(lhs))
i616 = drop_ee(ALG6.prod(W(0, 3), 1, W(2, 2)))
rec('B37', i616 == single('e', 0, 3, 12 * mu))
c617 = ALG6.prod(W(3, 0), 0, single('e', 0, 3))
rec('B37', c617 == add(single('e', 2, 2, 9), single('wt', 0, 0, -36 * mu)))
r1 = drop_ee(ALG6.prod(W(3, 0), 0, ALG6.prod(W(0, 3), 1, W(2, 2))))
rec('B37', r1 == add(single('e', 2, 2, 108 * mu), single('wt', 0, 0, -432 * mu ** 2)))
print("(6.16) w[0,3]_(1)w[2,2] mod e^2 =", show(i616), "; (6.17) w[3,0]_(0)e[0,3] =", show(c617), "; (6.18) =", show(r1))
i619 = ALG6.prod(W(3, 0), 0, W(2, 2))
i619l = drop_ee(i619)
rec('B37', i619l == add(scal(6, W(4, 1)), single('e', 3, 0, 4 * mu, 1)))
c620a = ALG6.prod(W(0, 3), 1, W(4, 1))
c620b = ALG6.prod(W(0, 3), 1, single('e', 3, 0, 1, 1))
rec('B37', c620a == single('e', 2, 2, 72 * mu) and c620b == add(single('e', 2, 2, -9), single('wt', 0, 0, 36 * mu)))
r2 = drop_ee(scal(-1, ALG6.prod(W(0, 3), 1, i619)))
rec('B37', r2 == add(single('e', 2, 2, -396 * mu), single('wt', 0, 0, -144 * mu ** 2)))
print("(6.19) w[3,0]_(0)w[2,2] mod e^2 =", show(i619l), "; ee part:", show({k: v for k, v in i619.items() if k not in i619l}))
print("(6.20) w[0,3]_(1)w[4,1] =", show(c620a), "; w[0,3]_(1) d e[3,0] =", show(c620b), "; (6.21) -w[0,3]_(1)(...) =", show(r2))
diff = add(lhs, scal(-1, add(r1, r2)))
sol = sp.solve(sp.expand(diff.get(((('wt', 0, 0), 0),), 0)).subs(al, sp.Symbol('S') - ga), sp.Symbol('S'))
rec('B37', set(diff) == {((('wt', 0, 0), 0),)} and sol == [-384 * mu ** 2])
mu2v = sp.Rational(1, 120) * (sp.I / (2 * sp.pi)) ** 2
print("(6.22) lhs - rhs =", show(diff), "; e[2,2] terms cancel:", ((('e', 2, 2), 0),) not in diff, "; (6.23) alpha + gamma =", sol,
      "=", sp.simplify(sol[0].subs(mu, sp.sqrt(mu2v))) if sol else None, ":", OK['B37'])
print("     (6.6c) variant used here does not enter (6.13)-(6.22); with the printed (6.6c):",
      drop_ee(Algebra({**data6, ('w', 'f'): d_wf_factory({'mu': True, 'c66': 'printed'})},
                      bilinear={(('w', 3, 0), ('w', 0, 3)): NO('w', 0, 0, 'wt', 0, 0, b44)}, strict=False).prod(i613, 1, W(2, 2))) == lhs)

rows = ['B17', 'B19', 'B20', 'B21', 'B34', 'B35', 'B36', 'B37']
print("checks: vertex-algebra n-th products from (2.21), (B.13), (4.2)-(4.4), (6.5), (6.6), (6.9)-(6.10); Jacobi scans; flint rank for (B.8)")
print("rows PASS:", [r for r in rows if OK.get(r)], "; FAIL:", [r for r in rows if not OK.get(r)])
print("RESULT Bittleston chiral algebra: replay %s (B17 (4.6) misprints, B34 (D.15) index, B35 (6.6c) simple pole recorded)"
      % ("PASS" if all(OK.get(r) for r in rows) else "FAIL"))
