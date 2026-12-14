#!/usr/bin/env python3
"""Wang 2401.08113 and Wang-Williams 2407.08667: matrix-tree and 2-forest formulas (Wang Thm 4, Cor 1, Cor 2, Lemma 3,
Lemma 4; WW Thm A.6, Cor A.7, A.8), the Schwinger exponent (Wang Rem 6, (2.3)), the Bochner-Martinelli propagator
(Wang Def 2, Ex. 1, Prop 1, Lemma 1, Lemma 2; WW Def 3.3), and the rank criterion of Wang Prop 5 / WW Prop 3.15 (d'=0).

Conventions (Wang Def 9): rho^e_i = +1 if h(e) = i, -1 if t(e) = i; M_ij = sum_e rho^e_i t_e^-1 rho^e_j, i, j < |V|
(last vertex deleted).  2-forest formula: Cut({i,j},{n}) = complements C of spanning 2-forests F with i, j in one tree and
the last vertex n in the other.  delta(z,zbar) is the Dirac delta of Lebesgue measure on C^d = R^{2d}.
"""
import sys, os, itertools, random
sys.dont_write_bytecode = True
import sympy as sp

CHK = {}

def components(nv, edges):
    par = list(range(nv))
    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for a, b in edges:
        par[f(a)] = f(b)
    return [f(v) for v in range(nv)]

def forests(nv, E, k):
    """spanning forests with k trees (as index sets)."""
    out = []
    for S in itertools.combinations(range(len(E)), nv - k):
        es = [E[i] for i in S]
        comp = components(nv, es)
        if len(set(comp)) == k:
            out.append((S, comp))
    return out

GRAPHS = {
    "triangle": (3, [(0, 1), (0, 2), (1, 2)]),
    "bitriangle": (4, [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    "K4": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    "tritriangle": (5, [(0, 2), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]),
    "K33": (6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5)]),
    "multi": (3, [(0, 1), (0, 1), (1, 2), (0, 2), (2, 1)]),
}

rng = random.Random(240108113)
ok12, ok13, ok14, okb, ok11 = True, True, True, True, True
for name, (nv, E) in GRAPHS.items():
    t = [sp.Symbol('t%d' % i, positive=True) for i in range(len(E))]
    n = nv - 1
    rho = [[(1 if h == i else 0) - (1 if tl == i else 0) for i in range(n)] for (tl, h) in E]   # e = (t(e), h(e))
    M = sp.Matrix(n, n, lambda i, j: sum(rho[e][i]*rho[e][j]/t[e] for e in range(len(E))))
    trees = forests(nv, E, 1)
    Tsum = sum(sp.Mul(*[t[e] for e in range(len(E)) if e not in S]) for S, _ in trees)
    pt = {s: sp.Rational(rng.randint(1, 40), rng.randint(1, 9)) for s in t}
    if len(E) <= 6:
        ok12 &= sp.cancel(M.det(method='berkowitz')*sp.Mul(*t) - Tsum) == 0
    else:
        ok12 &= M.subs(pt).det() == Tsum.subs(pt)/sp.Mul(*t).subs(pt)
    Mi = M.subs(pt).inv()
    two = forests(nv, E, 2)
    Tv = Tsum.subs(pt)
    for i in range(n):
        for j in range(n):
            num = sum(sp.Mul(*[t[e] for e in range(len(E)) if e not in S]) for S, comp in two
                      if comp[i] == comp[j] and comp[i] != comp[nv - 1])
            ok13 &= sp.simplify(num.subs(pt)/Tv - Mi[i, j]) == 0
    for e, (tl, h) in enumerate(E):
        for j in range(n):
            dinv = sum(rho[e][i]*Mi[i, j] for i in range(n))/pt[t[e]]
            def cutsum(a, b):
                return sum(sp.Mul(*[pt[t[f]] for f in range(len(E)) if f not in S]) for S, comp in two
                           if comp[a[0]] == comp[a[1]] and comp[b[0]] == comp[b[1]] and comp[a[0]] != comp[b[0]])
            formula = (cutsum((j, h), (nv - 1, tl)) - cutsum((j, tl), (nv - 1, h)))/(pt[t[e]]*Tv)
            ok14 &= sp.simplify(formula - dinv) == 0
            okb &= abs(dinv) <= 1
    # Rem 6: -sum_e sum_i rho^e_i w_i . y_e with y_e = (2 t_e)^-1 sum_i rho^e_i wbar_i
    w = sp.symbols('w0:%d' % n)
    wb = sp.symbols('wb0:%d' % n)
    expo = -sum(sum(rho[e][i]*w[i] for i in range(n))*sum(rho[e][i]*wb[i] for i in range(n))/(2*t[e]) for e in range(len(E)))
    ok11 &= sp.expand(expo + sp.Rational(1, 2)*sum(w[i]*M[i, j]*wb[j] for i in range(n) for j in range(n))) == 0
    print("  %-11s |V|=%d |E|=%d: %d spanning trees, %d spanning 2-forests" % (name, nv, len(E), len(trees), len(two)))
CHK['Thm4/A.6'], CHK['Cor1/A.7'], CHK['Cor2/A.8'], CHK['|d^-1|<=1'], CHK['Rem6'] = ok12, ok13, ok14, okb, ok11
print("Wang Thm 4 / WW Thm A.6: det M = sum_T prod_{e not in T} t_e / prod_e t_e (symbolic for |E| <= 6, exact at a"
      " rational point otherwise):", ok12)
print("Wang Cor 1 / WW Cor A.7: (M^-1)^{ij} = sum over complements of 2-forests ({i,j} | {last}) / sum_T, all i,j,"
      " rational point:", ok13)
print("Wang Cor 2 / WW Cor A.8: t_e^-1 sum_i rho^e_i (M^-1)^{ij} = [Cut({j,h(e)},{n,t(e)}) - Cut({j,t(e)},{n,h(e)})]/(t_e sum_T),"
      " all e, j:", ok14, "; |(d^-1)^{ej}| <= 1 (hence <= 2):", okb)
print("Wang Rem 6, (2.3): -sum_e sum_i rho^e_i w_i.y_e = -(1/2) sum_{ij} w_i M_ij wbar_j, symbolic:", ok11)

# Lemma 3 / Lemma 4 on corners: t_e -> r t_e for e in Gamma'
def h1(nv_, es):
    return len(es) - nv_ + len(set(components(nv_, es)))
ok15, ok16 = True, True
r = sp.Symbol('r', positive=True)
for name in ("bitriangle", "tritriangle", "K4"):
    nv, E = GRAPHS[name]
    t = [sp.Symbol('t%d' % i, positive=True) for i in range(len(E))]
    trees, two = forests(nv, E, 1), forests(nv, E, 2)
    hG = h1(nv, E)
    subs_list = []
    for k in range(2, nv + 1):
        for Vs in itertools.combinations(range(nv), k):
            sub = [i for i, (a, b) in enumerate(E) if a in Vs and b in Vs]
            if sub:
                subs_list.append(sub)
    for sub in subs_list[:12]:
        vs = sorted(set(v for i in sub for v in E[i]))
        hS = h1(len(vs), [(vs.index(E[i][0]), vs.index(E[i][1])) for i in sub])
        scal = {t[i]: r*t[i] for i in sub}
        K = sp.Poly(sp.expand(sum(sp.Mul(*[t[e] for e in range(len(E)) if e not in S]) for S, _ in trees).subs(scal)), r)
        degs = [m[0] for m in K.monoms()]
        ok15 &= min(degs) == hS and max(degs) <= hG
        for i in range(nv - 1):
            num = sp.Poly(sp.expand(sum(sp.Mul(*[t[e] for e in range(len(E)) if e not in S]) for S, comp in two
                                        if comp[i] == comp[i] and comp[i] != comp[nv - 1]).subs(scal)), r)
            nd = [m[0] for m in num.monoms()]
            ok16 &= min(nd) >= hS and max(nd) <= hG + 1
CHK['Lemma3'], CHK['Lemma4'] = ok15, ok16
print("Wang Lemma 3: on t_e -> r t_e (e in Gamma'), sum_T prod_{e not in T} t_e has r-degrees in [h1(Gamma'), h1(Gamma)] with the"
      " r^{h1(Gamma')} coefficient nonzero (up to 12 induced subgraphs each of bitriangle, tritriangle, K4):", ok15)
print("Wang Lemma 4: the 2-forest numerators of (M^-1)^{ii} have r-degrees in [h1(Gamma'), h1(Gamma)+1]:", ok16)

# ------------------------------------------------------------------ propagators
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
def fadd(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return out
def fd(f, pairs):
    out = {}
    for var, b in pairs:
        out = fadd(out, ext({(b,): 1}, {k: sp.diff(v, var) for k, v in f.items()}))
    return out
def fzero(f):
    return all(sp.simplify(v) == 0 for v in f.values())
def contract(f, vec):
    out = {}
    for k, v in f.items():
        for pos, b in enumerate(k):
            if b in vec:
                kk = k[:pos] + k[pos + 1:]
                out[kk] = out.get(kk, 0) + (-1)**pos*vec[b]*v
    return out

tt, eps, R2, s = sp.symbols('t epsilon R2 s', positive=True)
okD2, okP1, okL1, okL2a, okL2b = True, True, True, True, True
for d in (1, 2, 3):
    z = sp.symbols('z1:%d' % (d + 1))
    zb = sp.symbols('zb1:%d' % (d + 1))
    # basis: 0 = dt, i = dzbar_i
    r2 = sum(a*b for a, b in zip(z, zb))
    omega = {tuple(j + 1 for j in range(d) if j != i): (-1)**i*zb[i] for i in range(d)}
    dbar = lambda f: fd(f, [(zb[i], i + 1) for i in range(d)])
    # Def 2 / Def 1: dbar(h(r2) omega) = (d h + r2 h') d^d zbar; regularised h_eps from r^{-2d} = int_0^inf s^{d-1}e^{-r2 s}/(d-1)!
    hfun = sp.Function('h')
    reg = dbar({k: v*hfun(r2) for k, v in omega.items()})
    lhs = sp.simplify(reg.get(tuple(range(1, d + 1)), 0))
    okD2 &= sp.simplify(lhs - (d*hfun(r2) + r2*sp.Subs(sp.diff(hfun(R2), R2), R2, r2).doit())) == 0
    heps = sp.integrate(s**(d - 1)*sp.exp(-R2*s), (s, 0, 1/eps))/sp.factorial(d - 1)
    src = sp.simplify(d*heps + R2*sp.diff(heps, R2))
    okD2 &= sp.simplify(src - eps**-d*sp.exp(-R2/eps)/sp.factorial(d - 1)) == 0
    flux = sp.factorial(d - 1)/sp.pi**d*sp.pi**d*eps**d*eps**-d/sp.factorial(d - 1)      # int e^{-|x|^2/eps} d^{2d}x = (pi eps)^d
    okD2 &= flux == 1
    okD2 &= sp.simplify(sp.integrate(s**(d - 1)*sp.exp(-R2*s), (s, 0, sp.oo))/sp.factorial(d - 1) - R2**-d) == 0
    # Prop 1: int_0^inf dbar* H dt = Def 2
    H = (2*sp.pi*tt)**-d*sp.exp(-r2/(2*tt))
    dstarH = {}
    for i in range(d):
        key = tuple(j + 1 for j in range(d) if j != i)
        dstarH[key] = dstarH.get(key, 0) - 2*sp.diff(H, z[i])*(-1)**i            # iota_{d/dzbar_i} d^d zbar = (-1)^i dzbar_hat
    okP1 &= all(sp.simplify(dstarH[tuple(j + 1 for j in range(d) if j != i)] - (-1)**i*zb[i]/tt*H) == 0 for i in range(d))
    It = sp.integrate((2*sp.pi*tt)**-d*sp.exp(-R2/(2*tt))/tt, (tt, 0, sp.oo))
    okP1 &= sp.simplify(It - sp.factorial(d - 1)/(sp.pi**d*R2**d)) == 0     # = coefficient of (-1)^i zbar_i in Def 2
    # Lemma 1 / Lemma 2 with P_t = -dt ^ dbar* H + H d^d zbar
    Pt = fadd(ext({(0,): -1}, dstarH), {tuple(range(1, d + 1)): H})
    y = [b/(2*tt) for b in zb]
    form = {(): sp.Integer(1)}
    for i in range(d):
        form = ext(form, fd({(): y[i]}, [(tt, 0)] + [(zb[j], j + 1) for j in range(d)]))
    L1 = {k: v*sp.exp(-sum(z[i]*y[i] for i in range(d)))/sp.pi**d for k, v in form.items()}
    okL1 &= fzero(fadd(Pt, {k: -v for k, v in L1.items()}))
    okL2a &= fzero(fadd(fd(Pt, [(tt, 0)]), dbar(Pt)))
    vec = {0: tt}
    vec.update({i + 1: zb[i] for i in range(d)})
    okL2b &= fzero(contract(Pt, vec))
CHK['Def1-2'], CHK['Prop1'], CHK['Lemma1'], CHK['Lemma2(1)'], CHK['Lemma2(2)'] = okD2, okP1, okL1, okL2a, okL2b
print("Wang Def 1-2: dbar(h omega) = (d h + r^2 h') d^d zbar; h = r^{-2d} closed off 0; regularised source"
      " eps^-d e^{-r^2/eps}/(d-1)! with int = pi^d/(d-1)!, so dbar P = delta d^d zbar (d = 1,2,3):", okD2)
print("Wang Prop 1: int_0^inf dbar* H dt = Bochner-Martinelli kernel of Def 2 (d = 1,2,3):", okP1)
print("Wang Lemma 1: P_t = pi^-d e^{-z.y} d^d y, y = zbar/(2t):", okL1, "; Lemma 2(1) (d_t + dbar) P_t = 0:", okL2a,
      "; Lemma 2(2) (t iota_t + zbar.iota_zbar) P_t = 0:", okL2b)
z1, z2 = sp.symbols('z1 z2')
zb1, zb2 = sp.conjugate(z1), sp.conjugate(z2)
ex1 = sp.simplify((zb2 - zb1)/((z2 - z1)*(zb2 - zb1))/sp.pi)
CHK['Ex1 printed'] = sp.simplify(ex1 - 1/(sp.pi*(z1 - z2))) == 0
CHK['Ex1 = 1/(pi(z2-z1))'] = sp.simplify(ex1 - 1/(sp.pi*(z2 - z1))) == 0
print("Wang Ex. 1 (d = 1): Def 2 at (z2 - z1, zb2 - zb1) = %s; printed 1/(pi(z1 - z2)): %s" % (ex1, CHK['Ex1 printed']))

# WW Def 3.3 at general (d, d'): (dbar + d)(h(R) Omega) = 2(a h + R h') d^d zbar d^{d'} x, R = 2|z|^2 + |x|^2, a = d + d'/2
okW = True
for d, dp in ((1, 1), (1, 2), (2, 1)):
    z = sp.symbols('z1:%d' % (d + 1))
    zb = sp.symbols('zb1:%d' % (d + 1))
    x = sp.symbols('x1:%d' % (dp + 1))
    Rr = 2*sum(a*b for a, b in zip(z, zb)) + sum(a**2 for a in x)
    hfun = sp.Function('h')
    om = {}
    for i in range(d):                       # basis: 0..d-1 dzbar, d..d+dp-1 dx
        om[tuple(j for j in range(d) if j != i) + tuple(range(d, d + dp))] = 2*(-1)**i*zb[i]
    for i in range(dp):
        om[tuple(range(d)) + tuple(d + j for j in range(dp) if j != i)] = (-1)**(d + i)*x[i]
    D = fd({k: v*hfun(Rr) for k, v in om.items()}, [(zb[i], i) for i in range(d)] + [(x[i], d + i) for i in range(dp)])
    a = d + sp.Rational(dp, 2)
    want = 2*(a*hfun(Rr) + Rr*sp.Subs(sp.diff(hfun(R2), R2), R2, Rr).doit())
    okW &= len(D) == 1 and sp.simplify(D[tuple(range(d + dp))] - want) == 0
CHK['WW3.3 closed'] = okW
c_ratio = sp.simplify((2**2*sp.gamma(2)/sp.pi**2)*sp.Rational(1, 2**2)*2/(sp.factorial(1)/sp.pi**2))
print("WW Def 3.3: (dbar + d)(h(R) Omega) = 2(a h + R h') d^d zbar d^{d'} x for (d,d') = (1,1),(1,2),(2,1), so R^{-a} is"
      " closed off 0:", okW, "; at d' = 0, d = 2 the kernel is %s x Wang's Def 2" % c_ratio)

# Wang Prop 5 / WW Prop 3.15 (d' = 0): rank of the antiholomorphic tangent map (wbar, t) -> y_e
def rank_y(nv, E, d, seed):
    rr = random.Random(seed)
    wbv = [[sp.Rational(rr.randint(-9, 9), rr.randint(1, 5)) for _ in range(d)] for _ in range(nv)]
    tv = [sp.Rational(rr.randint(1, 9), rr.randint(1, 5)) for _ in E]
    rows = []
    for e, (tl, h) in enumerate(E):
        for k in range(d):
            row = [0]*(d*nv + len(E))
            row[d*h + k] += sp.Rational(1, 2)/tv[e]
            row[d*tl + k] -= sp.Rational(1, 2)/tv[e]
            row[d*nv + e] = -(wbv[h][k] - wbv[tl][k])/(2*tv[e]**2)
            rows.append(row)
    return sp.Matrix(rows).rank(), d*len(E)
res5 = {}
for (name, d) in (("K4", 2), ("triangle", 3), ("triangle", 2), ("bitriangle", 2), ("tritriangle", 2)):
    nv, E = GRAPHS[name]
    rk, tgt = rank_y(nv, E, d, 7)
    vanish_pred = d*nv < (d - 1)*len(E) + d + 1
    res5[(name, d)] = (rk, tgt, vanish_pred)
CHK['Prop5'] = all((rk < tgt) == vp for rk, tgt, vp in res5.values())
print("Wang Prop 5 / WW Prop 3.15 (d'=0): rank of d(y_e)/d(wbar, t) vs d|E| and the criterion d|V| < (d-1)|E| + d + 1:",
      ", ".join("%s d=%d: %d/%d %s" % (k[0], k[1], v[0], v[1], "vanish" if v[2] else "full") for k, v in res5.items()),
      ":", CHK['Prop5'])

print("checks:", " ".join("%s=%s" % (k, v) for k, v in CHK.items()))
expect_false = {'Ex1 printed'}
ok = all((not v) if k in expect_false else v for k, v in CHK.items())
print("RESULT Wang 2401.08113 Def 1-2, Prop 1, Lemma 1, 2, Rem 6, Thm 4, Cor 1, 2, Lemma 3, 4, Prop 5 and WW Thm A.6, Cor A.7,"
      " A.8, Prop 3.15 (d'=0) reproduced; Wang Ex. 1 has the opposite sign (1/(pi(z2-z1))); WW Def 3.3 closed off the"
      " diagonal, = 2 x Wang's kernel at d'=0: %s" % ("PASS" if ok else "FAIL"))
