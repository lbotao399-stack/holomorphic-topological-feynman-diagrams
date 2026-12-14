r"""Checks of the fixed-vertex representation (DEFECT.md).  No htk import.

[chk 1] direct quadrature (mpmath) of the fiber integral for one and two integrated vertices
        vs posspace.fiber_exact and vs the formula of the theorem;
[chk 2] exact rational identity  fiber_exact == formula  (all dt- and dX_F-components, U_a, exponent)
        on the C^3 chain of explore/line-defects/chain.py and on random graphs with fixed vertices;
[chk 3] basicness: iota_E of the dt-part = 0 if C^a B_F X^a_F = 0 for all a (constant fixed values); generic count.

usage: python3 check_defect.py [ntrials]
"""
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations
from math import comb

import mpmath as mp

from posspace import QI, I_UNIT, fdet, idet, incidence, wedge, form_add, fiber_exact


# ------------------------------------------------------------------ formula of the theorem
def finv(A):
    n = len(A)
    M = [[QI.of(x) for x in row] + [QI(1 if i == j else 0) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c])
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def mat(A, B):
    return [[sum((QI.of(A[i][k]) * B[k][j] for k in range(len(B))), QI(0)) for j in range(len(B[0]))]
            for i in range(len(A))]


def relative_cycles(B, I, N):
    """Fundamental relative cycles: rows of ker B_I^T (unimodular), det(B_I^T; C) > 0."""
    if not I:
        return [[1 if e == c else 0 for e in range(N)] for c in range(N)], 1
    # Kruskal on the quotient graph (fixed vertices = one ground node) in edge order
    parent = {}

    def find(x):
        while parent.get(x, x) != x:
            x = parent[x]
        return x
    nodes = lambda v: v if v in I else "g"
    forest, cot = [], []
    for e in range(N):
        a, b = [v for v in range(len(B[e])) if B[e][v] == 1], [v for v in range(len(B[e])) if B[e][v] == -1]
        a = nodes(a[0]) if a else None
        b = nodes(b[0]) if b else None
        ra, rb = find(a), find(b)
        if ra == rb:
            cot.append(e)
        else:
            parent[ra] = rb
            forest.append(e)
    assert len(forest) == len(I)
    BF = [[B[e][v] for v in I] for e in forest]       # square, unimodular
    BFTinv = finv([[BF[r][c] for r in range(len(forest))] for c in range(len(I))])
    C = []
    for c in cot:
        rhs = [QI(-B[c][v]) for v in I]
        x = [sum((BFTinv[i][j] * rhs[j] for j in range(len(I))), QI(0)) for i in range(len(I))]
        row = [Fr(0)] * N
        row[c] = Fr(1)
        for k, e in enumerate(forest):
            assert not x[k].im and x[k].re.denominator == 1
            row[e] = x[k].re
        C.append(row)
    G = [[B[e][v] for e in range(N)] for v in I] + C
    d = idet(G)
    eps = 1
    if d < 0 and C:
        C[0] = [-x for x in C[0]]
        d = -d
    elif d < 0:
        eps, d = -1, -d          # m = 0: no cycle row to reorient; sign det(B_I^T) kept
    BtB = [[sum(B[e][v] * B[e][w] for e in range(N)) for w in I] for v in I]
    assert d == idet(BtB), "|det(B_I^T; C)| != det(B_I^T B_I)"
    return C, eps


def pfaffian_wick(psibar, A, idx):
    """E[ psi_{idx[0]} ^ ... ]  with mean one-forms psibar[r] and covariance two-forms A[r][s]."""
    if not idx:
        return {0: QI(1)}
    r, rest = idx[0], idx[1:]
    out = wedge(psibar[r], pfaffian_wick(psibar, A, rest))
    if A is not None:
        for j, s in enumerate(rest):
            term = wedge(A[r][s], pfaffian_wick(psibar, A, rest[:j] + rest[j + 1:]))
            out = form_add(out, term, -1 if j & 1 else 1)
    return out


def fiber_formula(nv, edges, t, dirs):
    N = len(edges)
    B = incidence(nv, edges)
    D = len(dirs)
    Lam = [[Fr(0)] * nv for _ in range(nv)]
    for e, (a, b) in enumerate(edges):
        g = 1 / Fr(t[e])
        Lam[a][a] += g
        Lam[b][b] += g
        Lam[a][b] -= g
        Lam[b][a] -= g
    bit = N
    Gs, Us, expo, ms, Isz, sign_extra = [], [], QI(0), [], [], []
    for dspec in dirs:
        kind, fixed, source = dspec[:3]
        anti = dspec[3] if len(dspec) > 3 else {}
        I = [v for v in range(nv) if v not in fixed]
        F = [v for v in range(nv) if v in fixed]
        fbit = {f: bit + j for j, f in enumerate(F)}
        bit += len(F)
        m = N - len(I)
        ms.append(m)
        Isz.append(len(I))
        A = [[Lam[v][w] for w in I] for v in I]
        Ainv = finv(A) if I else []
        LIF = [[Lam[v][f] for f in F] for v in I]
        E = [[-x for x in row] for row in mat(Ainv, LIF)] if I else []
        S = [[QI(Lam[f][g]) - sum((QI(Lam[f][v]) * mat(Ainv, LIF)[i][j] for i, v in enumerate(I)), QI(0))
              for j, g in enumerate(F)] for f in F]
        if kind == "hol":
            sig = [QI.of(source.get(v, 0)) for v in I]
            Xb = [QI.of(fixed[f][1]) for f in F]
            Xh = [QI.of(fixed[f][0]) for f in F]
            expo = expo - sum((Xh[i] * S[i][j] * Xb[j] for i in range(len(F)) for j in range(len(F))), QI(0))
            expo = expo + sum((sig[k] * E[k][j] * Xh[j] for k in range(len(I)) for j in range(len(F))), QI(0))
            mu = [QI.of(anti.get(v, 0)) for v in I]
            expo = expo + sum((mu[k] * Ainv[k][j] * sig[j] for k in range(len(I)) for j in range(len(I))), QI(0))
            expo = expo + sum((mu[k] * E[k][j] * Xb[j] for k in range(len(I)) for j in range(len(F))), QI(0))
        else:
            kap = [QI.of(source.get(v, 0)) for v in I]
            sig = [I_UNIT * x for x in kap]
            Xb = [QI.of(fixed[f]) for f in F]
            expo = expo - sum((Xb[i] * S[i][j] * Xb[j] for i in range(len(F)) for j in range(len(F))), QI(0))
            expo = expo + 2 * I_UNIT * sum((kap[k] * E[k][j] * Xb[j] for k in range(len(I)) for j in range(len(F))), QI(0))
            expo = expo - sum((kap[i] * Ainv[i][j] * kap[j] for i in range(len(I)) for j in range(len(I))), QI(0))
        # harmonic extension of the fixed values plus the grounded source solution, on all vertices
        pot = {}
        for k, v in enumerate(I):
            pot[v] = sum((Ainv[k][j] * sig[j] for j in range(len(I))), QI(0)) + \
                sum((E[k][j] * Xb[j] for j in range(len(F))), QI(0))
        for j, f in enumerate(F):
            pot[f] = Xb[j]
        Jbar = [(pot[a] - pot[b]) / Fr(t[e]) for e, (a, b) in enumerate(edges)]
        C, eps_a = relative_cycles(B, I, N)
        sign_extra.append(eps_a)
        M = [[sum(C[r][e] * C[s][e] * Fr(t[e]) for e in range(N)) for s in range(m)] for r in range(m)]
        U = fdet(M) if m else QI(1)
        assert not U.im
        Us.append(U.re)
        cbar = []
        for r in range(m):
            f1 = {}
            for e in range(N):
                if C[r][e]:
                    f1[1 << e] = f1.get(1 << e, QI(0)) - C[r][e] * Jbar[e]
                    for f in F:
                        if B[e][f]:
                            f1[1 << fbit[f]] = f1.get(1 << fbit[f], QI(0)) + C[r][e] * B[e][f]
            cbar.append({k: v for k, v in f1.items() if v})
        Acov = None
        if kind == "real" and m:
            Minv = finv(M)
            P = [[sum((C[r][e] * Minv[r][s] * C[s][f] for r in range(m) for s in range(m)), QI(0))
                  for f in range(N)] for e in range(N)]
            Acov = [[{} for _ in range(m)] for _ in range(m)]
            for r in range(m):
                for s in range(m):
                    tf = {}
                    for e in range(N):
                        for f in range(N):
                            if e == f or not C[r][e] or not C[s][f]:
                                continue
                            v = QI(Fr(-1, 2) * C[r][e] * C[s][f]) * P[e][f]
                            tf = form_add(tf, wedge({1 << e: QI(1)}, {1 << f: QI(1)}), v)
                    Acov[r][s] = tf
        Gs.append(pfaffian_wick(cbar, Acov, list(range(m))))
    sign = comb(N, 2) * comb(D, 2) + sum(ms[a] * Isz[b] for a in range(D) for b in range(a + 1, D))
    sgn = -1 if sign & 1 else 1
    for x in sign_extra:
        sgn *= x
    form = {0: QI(sgn)}
    for G in Gs:
        form = wedge(form, G)
    return dict(form=form, U=Us, expo=expo, m=ms, I=Isz)


# ------------------------------------------------------------------ [chk 1] direct quadrature
def mq(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator


def chk1():
    mp.mp.dps = 20
    out = []
    # (a) real line, one integrated vertex v=1 between fixed 0 (u=a) and 2 (u=b): edges 0->1, 1->2
    a, b, kap, t1, t2 = Fr(1, 3), Fr(-2, 5), Fr(3, 4), Fr(2, 3), Fr(5, 4)
    dirs = [("real", {0: a, 2: b}, {1: kap})]
    ex = fiber_exact(3, [(0, 1), (1, 2)], [t1, t2], dirs)
    fo = fiber_formula(3, [(0, 1), (1, 2)], [t1, t2], dirs)
    pre = mq(t1) ** -0.5 * mq(t2) ** -0.5 / mp.sqrt(mp.pi)
    T1, T2, KAP = mq(t1), mq(t2), mq(kap)
    wgt = lambda u: pre * mp.exp(-(mq(a) - u) ** 2 / T1 - (u - mq(b)) ** 2 / T2 + 2j * KAP * u)
    # theta_1 ^ theta_2 top in du:  du ^ (J_1 dt_1 + J_2 dt_2 + (dX_0 terms) ...) ; dt-components only
    J1 = lambda u: (mq(a) - u) / T1
    J2 = lambda u: (u - mq(b)) / T2
    q1 = mp.quad(lambda u: wgt(u) * J1(u), [-mp.inf, 0, mp.inf])
    q2 = mp.quad(lambda u: wgt(u) * J2(u), [-mp.inf, 0, mp.inf])
    for e, q in ((0, q1), (1, q2)):
        c = ex["form"].get(1 << e, QI(0))
        U = ex["U"][0]
        val = (mq(c.re) + 1j * mq(c.im)) * mq(U) ** -0.5 * mp.exp(mq(ex["expo"].re) + 1j * mq(ex["expo"].im))
        rel = abs(val - q) / abs(q)
        out.append(("real 1-vertex, coefficient of dt_%d" % e, rel))
    ok_formula = (ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"])
    out.append(("real 1-vertex, fiber_exact == formula (exact)", 0 if ok_formula else 1))
    # (b) real line, two integrated vertices 1,2 between fixed 0 (a) and 3 (b): chain; coefficient of dt_0 dt_2
    ts = [Fr(1, 2), Fr(3, 2), Fr(2, 3)]
    k1, k2 = Fr(1, 2), Fr(-1, 3)
    dirs = [("real", {0: a, 3: b}, {1: k1, 2: k2})]
    E = [(0, 1), (1, 2), (2, 3)]
    ex = fiber_exact(4, E, ts, dirs)
    fo = fiber_formula(4, E, ts, dirs)
    pre = mq(1) / (mp.sqrt(mq(ts[0] * ts[1] * ts[2])) * mp.pi)
    TS = [mq(x) for x in ts]

    def integrand(u1, u2, which):
        x = [mq(a), u1, u2, mq(b)]
        J = [(x[i] - x[i + 1]) / TS[i] for i in range(3)]
        w = pre * mp.exp(-sum((x[i] - x[i + 1]) ** 2 / TS[i] for i in range(3)) + 2j * (mq(k1) * u1 + mq(k2) * u2))
        return w * which(J)
    # top du1 du2 part of theta_0 theta_1 theta_2 = sum over S (|S|=1) ... ; use generic value via exact engine
    # and compare each dt_e coefficient with the direct integral of the corresponding current polynomial:
    # theta_e = sum_v B_ev du_v - J_e dt_e;  top part coefficient of dt_e (S = {e}):
    B = incidence(4, E)
    for e in range(3):
        Sc = [f for f in range(3) if f != e]
        d = idet([[B[f][v] for v in (1, 2)] for f in Sc])
        sg = sum(1 for f in Sc if f > e)
        coef = d * (-1) ** sg
        q = mp.quad(lambda u1, u2: integrand(u1, u2, lambda J: -J[e]), [-mp.inf, 0, mp.inf], [-mp.inf, 0, mp.inf])
        q *= coef
        c = ex["form"].get(1 << e, QI(0))
        val = (mq(c.re) + 1j * mq(c.im)) * mq(ex["U"][0]) ** -0.5 * mp.exp(mq(ex["expo"].re) + 1j * mq(ex["expo"].im))
        out.append(("real 2-vertex chain, coefficient of dt_%d" % e, abs(val - q) / abs(q)))
    ok_formula = (ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"])
    out.append(("real 2-vertex chain, fiber_exact == formula (exact)", 0 if ok_formula else 1))
    # (b') real line, integrated 1,2; fixed 0 (a), 3 (b); edges 0->1, 1->2, 2->3, 1->3: m = 2,
    #      coefficient of dt_e dt_f = sgn det B[S^c,I] E[J_e J_f]  (mean^2 + covariance)
    E4 = [(0, 1), (1, 2), (2, 3), (1, 3)]
    t4 = [Fr(1, 2), Fr(3, 2), Fr(2, 3), Fr(5, 4)]
    T4 = [mq(x) for x in t4]
    dirs = [("real", {0: a, 3: b}, {1: k1, 2: k2})]
    ex = fiber_exact(4, E4, t4, dirs)
    fo = fiber_formula(4, E4, t4, dirs)
    B4 = incidence(4, E4)
    pre4 = mq(1) / (mp.sqrt(T4[0] * T4[1] * T4[2] * T4[3]) * mp.pi)

    def integrand4(u1, u2, e, f):
        x = [mq(a), u1, u2, mq(b)]
        J = [(x[p] - x[q]) / T4[k] for k, (p, q) in enumerate(E4)]
        w = pre4 * mp.exp(-sum((x[p] - x[q]) ** 2 / T4[k] for k, (p, q) in enumerate(E4))
                          + 2j * (mq(k1) * u1 + mq(k2) * u2))
        return w * J[e] * J[f]
    for e, f in [(0, 2), (1, 3), (0, 3)]:
        Sc = [g for g in range(4) if g not in (e, f)]
        d = idet([[B4[g][v] for v in (1, 2)] for g in Sc])
        sg = sum(1 for h in (e, f) for g in Sc if g > h)
        q = mp.quad(lambda u1, u2: integrand4(u1, u2, e, f), [-mp.inf, 0, mp.inf], [-mp.inf, 0, mp.inf])
        q *= d * (-1) ** sg
        c = ex["form"].get((1 << e) | (1 << f), QI(0))
        val = (mq(c.re) + 1j * mq(c.im)) * mq(ex["U"][0]) ** -0.5 * mp.exp(mq(ex["expo"].re) + 1j * mq(ex["expo"].im))
        out.append(("real m=2 graph, coefficient of dt_%d dt_%d (Wick pair)" % (e, f), abs(val - q) / abs(q)))
    ok_formula = (ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"])
    out.append(("real m=2 graph, fiber_exact == formula (exact)", 0 if ok_formula else 1))
    # (c) complex line, one integrated vertex between fixed points, source lam, two directions hol (D=2)?
    #     here D = 1: theta_1 ^ theta_2 with zbar slots, holomorphic source
    za, zb, lam = QI(Fr(1, 2), Fr(1, 3)), QI(Fr(-1, 4), Fr(2, 3)), QI(Fr(2, 3), Fr(-1, 2))
    conj = lambda z: QI(z.re, -z.im)
    dirs = [("hol", {0: (za, conj(za)), 2: (zb, conj(zb))}, {1: lam})]
    ex = fiber_exact(3, [(0, 1), (1, 2)], [t1, t2], dirs)
    fo = fiber_formula(3, [(0, 1), (1, 2)], [t1, t2], dirs)
    cz = lambda q: mp.mpc(mq(q.re), mq(q.im))
    A_, B_, L_ = cz(za), cz(zb), cz(lam)

    def hint(x, y, e):
        z = mp.mpc(x, y)
        zb_ = mp.conj(z)
        w = mp.exp(-abs(A_ - z) ** 2 / T1 - abs(z - B_) ** 2 / T2 + L_ * z) / (mp.pi * T1 * T2)
        J = [(mp.conj(A_) - zb_) / T1, (zb_ - mp.conj(B_)) / T2]
        return w * J[e]
    for e in range(2):
        q = mp.quad(lambda x, y: hint(x, y, e), [-mp.inf, 0, mp.inf], [-mp.inf, 0, mp.inf])
        c = ex["form"].get(1 << e, QI(0))
        val = cz(c) / mq(ex["U"][0]) * mp.exp(cz(ex["expo"]))
        # top dzbar part: theta_1^theta_2 -> dzbar ^ (J_1 dt_1 + J_2 dt_2); engine includes -J sign and minors
        out.append(("hol 1-vertex, coefficient of dt_%d" % e, abs(val - q) / abs(q)))
    ok_formula = (ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"])
    out.append(("hol 1-vertex, fiber_exact == formula (exact)", 0 if ok_formula else 1))
    return out


# ------------------------------------------------------------------ [chk 2] exact identity
def random_case(rng):
    while True:
        nv = rng.randint(3, 5)
        N = rng.randint(nv - 1, nv + 2)
        edges = []
        for _ in range(N):
            a, b = rng.sample(range(nv), 2)
            edges.append((a, b))
        # connected?
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        for a, b in edges:
            par[f(a)] = f(b)
        if len({f(v) for v in range(nv)}) == 1:
            break
    D = rng.randint(1, 3)
    dirs = []
    for a in range(D):
        kind = rng.choice(["real", "hol"])
        k = rng.randint(1, nv - 1)
        F = rng.sample(range(nv), k)
        rq = lambda: Fr(rng.randint(-4, 4), rng.randint(1, 3))
        if kind == "real":
            fixed = {v: rq() for v in F}
            source = {v: rq() for v in range(nv) if v not in F and rng.random() < 0.7}
        else:
            fixed = {}
            for v in F:
                z = QI(rq(), rq())
                fixed[v] = (z, QI(z.re, -z.im))
            source = {v: QI(rq(), rq()) for v in range(nv) if v not in F and rng.random() < 0.7}
            anti = {v: QI(rq(), rq()) for v in range(nv) if v not in F and rng.random() < 0.5}
            dirs.append((kind, fixed, source, anti))
            continue
        dirs.append((kind, fixed, source))
    dirs.sort(key=lambda d: d[0] != "real")
    t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]
    return nv, edges, t, dirs


def chain_c3():
    """explore/line-defects/chain.py: w - X - Y - z, endpoints (w,0,0), (z,0,0), three holomorphic directions."""
    w, z = QI(Fr(3, 2), Fr(1, 2)), QI(Fr(-1, 3), Fr(1, 4))
    conj = lambda q: QI(q.re, -q.im)
    zero = (QI(0), QI(0))
    dirs = [("hol", {0: (w, conj(w)), 3: (z, conj(z))}, {1: QI(Fr(1, 2)), 2: QI(Fr(-2, 3))}),
            ("hol", {0: zero, 3: zero}, {1: QI(Fr(1, 3)), 2: QI(1)}),
            ("hol", {0: zero, 3: zero}, {1: QI(Fr(-1, 2)), 2: QI(Fr(1, 5))})]
    return 4, [(0, 1), (1, 2), (2, 3)], [Fr(2), Fr(3, 2), Fr(5, 3)], dirs


def basic_defect(form, t, N):
    """iota_E of the dt-part (dX_F set to 0)."""
    out = {}
    for k, v in form.items():
        if k >= (1 << N):
            continue
        bits = [e for e in range(N) if k >> e & 1]
        for j, e in enumerate(bits):
            kk = k ^ (1 << e)
            out[kk] = out.get(kk, QI(0)) + (v * Fr(t[e]) if j % 2 == 0 else -v * Fr(t[e]))
    return {k: v for k, v in out.items() if v}


def chk2(ntrials, rng):
    res = []
    nv, E, t, dirs = chain_c3()
    ex, fo = fiber_exact(nv, E, t, dirs), fiber_formula(nv, E, t, dirs)
    ok = ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"]
    # chain.py: currents (z-w)/sum t in the tangent direction without sources, covariance, Schur complement
    res.append(("C^3 chain (line-defects/chain.py), N=3, m_a=(1,1,1)", ok, len(ex["form"]), ex["m"]))
    nok, nterms, nfix = 0, 0, 0
    for _ in range(ntrials):
        nv, E, t, dirs = random_case(rng)
        ex, fo = fiber_exact(nv, E, t, dirs), fiber_formula(nv, E, t, dirs)
        ok = ex["form"] == fo["form"] and ex["U"] == fo["U"] and ex["expo"] == fo["expo"]
        nok += ok
        nterms += len(ex["form"])
        nfix += sum(len(d[1]) >= 2 for d in dirs)
    res.append(("random graphs (identical/total, form terms, directions with |F_a|>=2)", nok, ntrials, nterms, nfix))
    return res


def chk3(rng, ntrials=40):
    """iota_E(form) vanishes when every C^a B_F X^a_F = 0 (all fixed values equal per direction)."""
    nb, tot, nflat_nb, nflat_tot = 0, 0, 0, 0
    for _ in range(ntrials):
        nv, E, t, dirs = random_case(rng)
        nd = []
        for kind, fixed, src, *rest in dirs:
            if kind == "real":
                c = Fr(rng.randint(-3, 3))
                nd.append((kind, {v: c for v in fixed}, src))
            else:
                z = QI(rng.randint(-3, 3), rng.randint(-3, 3))
                nd.append((kind, {v: (z, QI(z.re, -z.im)) for v in fixed}, src))
        ex = fiber_exact(nv, E, t, nd)
        tot += 1
        nb += not basic_defect(ex["form"], t, len(E))
        if any(len(d[1]) >= 2 for d in dirs):
            nflat_tot += 1
            nflat_nb += bool(basic_defect(fiber_exact(nv, E, t, dirs)["form"], t, len(E)))
    return nb, tot, nflat_nb, nflat_tot


def main():
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rng = random.Random(20261214)
    t0 = time.time()
    print("[chk 1] direct quadrature (mpmath, 20 digits)")
    for label, rel in chk1():
        print("   %-55s rel.diff %.1e" % (label, float(rel)))
    print("[chk 2] exact identity fiber_exact == fiber_formula")
    for row in chk2(ntr, rng):
        print("   ", row)
    nb, tot, nnb, ntot = chk3(rng)
    print("[chk 3] constant fixed values per direction: iota_E(dt-part) = 0 in %d/%d cases" % (nb, tot))
    print("        generic fixed values (some |F_a| >= 2): iota_E(dt-part) != 0 in %d/%d cases" % (nnb, ntot))
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
