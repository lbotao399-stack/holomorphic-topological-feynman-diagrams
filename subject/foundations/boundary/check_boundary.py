r"""Checks of the boundary (image-propagator) representation, BOUNDARY.md.  No htk import.

[chk 1] mpmath quadrature on the half-line / quarter-plane itself (no unfolding): literal wedge of the image
        propagators over all real directions, every coefficient, vs the formula;
[chk 2] exact rational identity  route 1 == route 2 == formula  (every dt- and dX_f-coefficient, all U_a, exponents),
        random graphs: Dirichlet / Neumann / per-edge BC, fixed vertices (also none, also on u = 0),
        holomorphic and full-line real directions, corners (two boundary directions);
[chk 3] signed incidence: minors |det B^s[S,I]| = 2^{c(S)} or 0 (combinatorial prediction), rank criterion,
        Gram identity (det G)^2 = det(B_I^T B_I) det(C C^T), count of non-unimodular sign patterns;
[chk 4] edge reversal: (e, eta_e) -> (e reversed, -eta_e) multiplies the integral by (-1)^D;
[chk 5] negative controls (must fail): BC weight swapped, unimodular normalization of DEFECT S3/S9,
        parity rule without (-1)^{out(v)}, plain sources e^{2i kappa u}, missing 2^{-k}.

usage: python3 check_boundary.py [ntrials] [nquad]
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, lcm, gcd

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from halfspace import (QI, I_UNIT, fdet, idet, wedge, form_add, _sign_merge, signed_incidence, chi, chi_wrong,  # noqa
                       weight, literal_top, assign_bits, reorder_sign, combine, route1_total, route2_total)
from check_defect import finv, mat, pfaffian_wick  # noqa: E402  (../defects, imported unchanged)


# ------------------------------------------------------------------ formula (Theorem, BOUNDARY.md section 3)
def left_kernel(B, I, N):
    """integer rows c with sum_e c_e B[e][v] = 0 for v in I (rational RREF of B_I^T)."""
    k = len(I)
    A = [[Fr(B[e][v]) for e in range(N)] for v in I]
    piv, r = [], 0
    for col in range(N):
        if r == k:
            break
        p = next((i for i in range(r, k) if A[i][col] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][col]
        A[r] = [x / pv for x in A[r]]
        for i in range(k):
            if i != r and A[i][col] != 0:
                f = A[i][col]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(col)
        r += 1
    C = []
    for fc in [c for c in range(N) if c not in piv]:
        vec = [Fr(0)] * N
        vec[fc] = Fr(1)
        for i, pc in enumerate(piv):
            vec[pc] = -A[i][fc]
        den = lcm(*[x.denominator for x in vec])
        vec = [int(x * den) for x in vec]
        g = 0
        for x in vec:
            g = gcd(g, x)
        C.append([Fr(x // g) for x in vec])
    return C


def formula_direction(nv, B, t, d, fbit, variant="true"):
    """one direction, incidence B (= B^s): Definition 4.3 with B -> B^s, U = prod t det A, eps = det(B_I^T B_I)/det G.
    Returns None if A = Lambda_II is singular (term absent)."""
    N = len(B)
    kind, fixed, source = d["kind"], d["fixed"], d["source"]
    anti = d.get("anti") or {}
    I = [v for v in range(nv) if v not in fixed]
    F = [v for v in range(nv) if v in fixed]
    Lam = [[sum((Fr(B[e][v] * B[e][w]) / Fr(t[e]) for e in range(N)), Fr(0)) for w in range(nv)] for v in range(nv)]
    A = [[Lam[v][w] for w in I] for v in I]
    detA = fdet(A).re if I else Fr(1)
    if detA == 0:
        return None
    Ainv = finv(A) if I else []
    LIF = [[Lam[v][f] for f in F] for v in I]
    AiL = mat(Ainv, LIF) if I and F else [[] for _ in I]
    E = [[-x for x in row] for row in AiL]
    S = [[QI(Lam[f][g]) - sum((QI(Lam[f][v]) * AiL[i][j] for i, v in enumerate(I)), QI(0))
          for j, g in enumerate(F)] for f in F]
    expo = QI(0)
    if kind == "hol":
        sig = [QI.of(source.get(v, 0)) for v in I]
        Xb = [QI.of(fixed[f][1]) for f in F]
        Xh = [QI.of(fixed[f][0]) for f in F]
        mu = [QI.of(anti.get(v, 0)) for v in I]
        expo = expo - sum((Xh[i] * S[i][j] * Xb[j] for i in range(len(F)) for j in range(len(F))), QI(0))
        expo = expo + sum((sig[k] * E[k][j] * Xh[j] for k in range(len(I)) for j in range(len(F))), QI(0))
        expo = expo + sum((mu[k] * Ainv[k][j] * sig[j] for k in range(len(I)) for j in range(len(I))), QI(0))
        expo = expo + sum((mu[k] * E[k][j] * Xb[j] for k in range(len(I)) for j in range(len(F))), QI(0))
    else:
        kap = [QI.of(source.get(v, 0)) for v in I]
        sig = [I_UNIT * x for x in kap]
        Xb = [QI.of(fixed[f]) for f in F]
        expo = expo - sum((Xb[i] * S[i][j] * Xb[j] for i in range(len(F)) for j in range(len(F))), QI(0))
        expo = expo + 2 * I_UNIT * sum((kap[k] * E[k][j] * Xb[j] for k in range(len(I)) for j in range(len(F))), QI(0))
        expo = expo - sum((kap[i] * Ainv[i][j] * kap[j] for i in range(len(I)) for j in range(len(I))), QI(0))
    pot = {}
    for k_, v in enumerate(I):
        pot[v] = sum((Ainv[k_][j] * sig[j] for j in range(len(I))), QI(0)) + \
            sum((E[k_][j] * Xb[j] for j in range(len(F))), QI(0))
    for j, f in enumerate(F):
        pot[f] = Xb[j]
    Jbar = [sum((pot[v] * Fr(B[e][v]) for v in range(nv) if B[e][v]), QI(0)) / Fr(t[e]) for e in range(N)]
    C = left_kernel(B, I, N)
    m = N - len(I)
    assert len(C) == m
    G = [[Fr(B[e][v]) for e in range(N)] for v in I] + C
    detG = fdet(G).re
    BtB = [[sum(Fr(B[e][v] * B[e][w]) for e in range(N)) for w in I] for v in I]
    dBtB = fdet(BtB).re if I else Fr(1)
    CCt = [[sum(C[r][e] * C[s][e] for e in range(N)) for s in range(m)] for r in range(m)]
    dCCt = fdet(CCt).re if m else Fr(1)
    assert detG * detG == dBtB * dCCt, "Gram identity"
    prodt = Fr(1)
    for x in t:
        prodt *= Fr(x)
    eps = dBtB / detG
    if variant == "unimodular":
        eps = Fr(1 if detG > 0 else -1)
        Mm = [[sum(C[r][e] * C[s][e] * Fr(t[e]) for e in range(N)) for s in range(m)] for r in range(m)]
        U = fdet(Mm).re if m else Fr(1)
    else:
        if m >= 1:
            C[0] = [x * eps for x in C[0]]
            eps = Fr(1)
        U = prodt * detA
        Mm = [[sum(C[r][e] * C[s][e] * Fr(t[e]) for e in range(N)) for s in range(m)] for r in range(m)]
        if m:
            assert fdet(Mm).re == U, "eps^2 det M = prod t det A"
        else:
            assert U == dBtB, "m = 0: prod t det A = det(B_I)^2"
    Mm = [[sum(C[r][e] * C[s][e] * Fr(t[e]) for e in range(N)) for s in range(m)] for r in range(m)]
    cbar = []
    for r in range(m):
        f1 = {}
        for e in range(N):
            if C[r][e]:
                f1[1 << e] = f1.get(1 << e, QI(0)) - C[r][e] * Jbar[e]
                for f in F:
                    if B[e][f]:
                        f1[1 << fbit[f]] = f1.get(1 << fbit[f], QI(0)) + C[r][e] * B[e][f]
        cbar.append({k_: v for k_, v in f1.items() if v})
    Acov = None
    if kind == "real" and m:
        Minv = finv(Mm)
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
    Gform = pfaffian_wick(cbar, Acov, list(range(m)))
    return dict(form=Gform, eps=eps, U=U, expo=expo, m=m, I=len(I), unimod=(abs(detG) == dBtB))


def formula_total(nv, edges, t, dirs, variant="true"):
    N = len(edges)
    bits = assign_bits(nv, N, dirs)
    per, nonuni = [], 0
    first = next((a for a, d in enumerate(dirs) if d.get("eta") is not None), None)
    for a_, (d, fb) in enumerate(zip(dirs, bits)):
        eta = d.get("eta")
        k = sum(1 for v in range(nv) if v not in d["fixed"])
        sigs = list(product((1, -1), repeat=N)) if eta is not None else [(1,) * N]
        acc = {}
        for s in sigs:
            out = formula_direction(nv, signed_incidence(nv, edges, s), t, d, fb,
                                    "unimodular" if variant == "unimodular" else "true")
            if out is None:
                continue
            nonuni += not out["unimod"]
            if eta is None:
                fac = Fr(1)
            else:
                w = weight(s, [-h for h in eta]) if (variant == "bc_swap" and a_ == first) else weight(s, eta)
                fac = Fr(w) if variant == "no_half" else Fr(w, 2 ** k)
            a = acc.setdefault((out["U"], out["expo"]), {})
            for msk, c in out["form"].items():
                a[msk] = a.get(msk, QI(0)) + c * out["eps"] * fac
        acc = {kk: {msk: c for msk, c in v.items() if c} for kk, v in acc.items()}
        per.append({kk: v for kk, v in acc.items() if v})
    return combine(per, reorder_sign(N, dirs, nv)), per, nonuni


# ------------------------------------------------------------------ [chk 1] quadrature, no unfolding
def literal_top_multi(nv, edges, t, dirs, sig, bits):
    """literal coefficient of [dX^0_I]...[dX^{D-1}_I] ^ omega in  wedge_e (theta^0_e ^ ... ^ theta^{D-1}_e)
    for sign patterns sig[a] (real directions); variables (a, v) a-major.  Returns fpoly."""
    N = len(edges)
    var = [(a, v) for a, d in enumerate(dirs) for v in range(nv) if v not in d["fixed"]]
    pos = {x: i for i, x in enumerate(var)}
    K = len(var)
    ibase = 1 + max([N - 1] + [b for fb in bits for b in fb.values()])
    Imask = sum(1 << (ibase + i) for i in range(K))
    zero = (0,) * K
    Bs = [signed_incidence(nv, edges, sig[a]) for a in range(len(dirs))]
    state = {(0, zero): QI(1)}
    left = N * len(dirs)
    for e in range(N):
        for a, d in enumerate(dirs):
            B = Bs[a]
            terms = []
            g = Fr(1) / Fr(t[e])
            const = QI(0)
            for v in range(nv):
                if not B[e][v]:
                    continue
                if v in d["fixed"]:
                    terms.append((1 << bits[a][v], zero, QI(B[e][v])))
                    const = const + QI(B[e][v]) * QI.of(d["fixed"][v])
                else:
                    terms.append((1 << (ibase + pos[(a, v)]), zero, QI(B[e][v])))
                    terms.append((1 << e, tuple(1 if i == pos[(a, v)] else 0 for i in range(K)), QI(-B[e][v] * g)))
            if const:
                terms.append((1 << e, zero, -const * g))
            left -= 1
            new = {}
            for (mask, mono), c in state.items():
                for tm, tmono, tc in terms:
                    if mask & tm:
                        continue
                    nm = mask | tm
                    if K - bin(nm & Imask).count("1") > left:
                        continue
                    key = (nm, tuple(x + y for x, y in zip(mono, tmono)))
                    val = c * tc
                    if _sign_merge(mask, tm) < 0:
                        val = -val
                    new[key] = new.get(key, QI(0)) + val
            state = {kk: vv for kk, vv in new.items() if vv}
    out = {}
    for (mask, mono), c in state.items():
        if mask & Imask != Imask:
            continue
        om = mask & ~Imask
        if _sign_merge(Imask, om) < 0:
            c = -c
        out[(om, mono)] = out.get((om, mono), QI(0)) + c
    return {kk: v for kk, v in out.items() if v}, var


def mq(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator


def mc(q):
    q = QI.of(q)
    return mp.mpc(mq(q.re), mq(q.im))


def quad_case(nv, edges, t, dirs, source_mode="projected"):
    """direct quadrature over [0,inf) (boundary) / R (full line) of every omega-coefficient (real directions)."""
    N = len(edges)
    bits = assign_bits(nv, N, dirs)
    pats = [list(product((1, -1), repeat=N)) if d.get("eta") is not None else [(1,) * N] for d in dirs]
    pieces = []
    var = None
    for sig in product(*pats):
        w = 1
        for a, d in enumerate(dirs):
            if d.get("eta") is not None:
                w *= weight(sig[a], d["eta"])
        top, var = literal_top_multi(nv, edges, t, dirs, sig, bits)
        if not top:
            continue
        Bs = [signed_incidence(nv, edges, sig[a]) for a in range(len(dirs))]
        pieces.append((w, Bs, {(mk, mo): mc(c) for (mk, mo), c in top.items()}))
    masks = sorted({mk for _, _, top in pieces for (mk, mo) in top})
    T = [mq(x) for x in t]
    pref = mp.mpf(1)
    for x in T:
        pref *= x ** (-mp.mpf(len(dirs)) / 2)
    pref /= mp.sqrt(mp.pi) ** len(var)
    chis = {}
    for a, d in enumerate(dirs):
        if d.get("eta") is not None:
            for v in range(nv):
                if v not in d["fixed"]:
                    chis[(a, v)] = chi(nv, edges, d["eta"], v)
    cache = {}

    def integrand(xs):
        if xs in cache:
            return cache[xs]
        X = {}
        for a, d in enumerate(dirs):
            for v in range(nv):
                X[(a, v)] = mq(d["fixed"][v]) if v in d["fixed"] else xs[var.index((a, v))]
        src = mp.mpc(1)
        for i, (a, v) in enumerate(var):
            kap = mq(dirs[a]["source"].get(v, 0))
            ph = mp.expj(2 * kap * xs[i])
            if dirs[a].get("eta") is not None and source_mode == "projected":
                src *= (ph - chis[(a, v)] / ph) / 2
            else:
                src *= ph
        out = dict.fromkeys(masks, mp.mpc(0))
        for w, Bs, top in pieces:
            ex = mp.mpf(0)
            for a in range(len(dirs)):
                for e in range(N):
                    xe = sum(Bs[a][e][v] * X[(a, v)] for v in range(nv) if Bs[a][e][v])
                    ex -= xe * xe / T[e]
            g = w * mp.exp(ex)
            for (mk, mo), c in top.items():
                val = c * g
                for i, p in enumerate(mo):
                    if p:
                        val *= xs[i] ** p
                out[mk] += val
        val = tuple(out[mk] * pref * src for mk in masks)
        cache[xs] = val
        return val
    ivs = []
    for (a, v) in var:
        ivs.append([0, 1, mp.inf] if dirs[a].get("eta") is not None else [-mp.inf, 0, mp.inf])
    res = {}
    for j, mk in enumerate(masks):
        if len(var) == 1:
            res[mk] = mp.quad(lambda x: integrand((x,))[j], ivs[0])
        elif len(var) == 2:
            res[mk] = mp.quad(lambda x, y: integrand((x, y))[j], ivs[0], ivs[1])
        else:
            raise NotImplementedError
    return res, len(cache)


def eval_total(tot, dirs):
    out = {}
    for (Us, ex), form in tot.items():
        fac = mp.exp(mc(ex))
        for U, d in zip(Us, dirs):
            fac *= mq(U) ** (-1 if d["kind"] == "hol" else -mp.mpf(1) / 2)
        for mk, c in form.items():
            out[mk] = out.get(mk, mp.mpc(0)) + mc(c) * fac
    return out


def quad_cases():
    a, b = Fr(1, 3), Fr(1, 2)
    cases = []
    for eta, lab in ((1, "N"), (-1, "D")):
        cases.append(("q1 %s: [0,inf), 0->1->2, fixed u0=1/3, u2=1/2" % lab, 3, [(0, 1), (1, 2)], [Fr(2, 3), Fr(5, 4)],
                      [dict(kind="real", fixed={0: a, 2: b}, source={1: Fr(3, 4)}, eta=(eta, eta))]))
    for eta, lab in ((1, "N"), (-1, "D")):
        cases.append(("q2 %s: [0,inf)^2, m=2, fixed u0=1/3, u3=1/4" % lab, 4, [(0, 1), (1, 2), (2, 3), (1, 3)],
                      [Fr(1, 2), Fr(3, 2), Fr(2, 3), Fr(5, 4)],
                      [dict(kind="real", fixed={0: a, 3: Fr(1, 4)}, source={1: Fr(1, 2), 2: Fr(-1, 3)},
                            eta=(eta,) * 4)]))
    for eta, lab in ((1, "N"), (-1, "D")):
        cases.append(("q3 %s: [0,inf)^2, no fixed vertex, 0->1->0" % lab, 2, [(0, 1), (1, 0)], [Fr(3, 4), Fr(2, 5)],
                      [dict(kind="real", fixed={}, source={0: Fr(1, 2), 1: Fr(-1, 3)}, eta=(eta, eta))]))
    cases.append(("q4 D: [0,inf) x R, D=2 (bdry, full line)", 3, [(0, 1), (1, 2)], [Fr(2, 3), Fr(5, 4)],
                  [dict(kind="real", fixed={0: a, 2: b}, source={1: Fr(3, 4)}, eta=(-1, -1)),
                   dict(kind="real", fixed={0: Fr(-1, 2), 2: Fr(1, 4)}, source={1: Fr(-1, 3)}, eta=None)]))
    cases.append(("q5 N,D: quarter plane, D=2 corner, per-edge BC", 3, [(0, 1), (2, 1)], [Fr(3, 2), Fr(4, 5)],
                  [dict(kind="real", fixed={0: a, 2: b}, source={1: Fr(1, 2)}, eta=(1, 1)),
                   dict(kind="real", fixed={0: Fr(1, 4), 2: Fr(0)}, source={1: Fr(-2, 3)}, eta=(-1, 1))]))
    return cases


def chk1(nquad):
    mp.mp.dps = 15
    rows = []
    for lab, nv, E, t, dirs in quad_cases()[:nquad]:
        t0 = time.time()
        q, npts = quad_case(nv, E, t, dirs)
        tot, _, _ = formula_total(nv, E, t, dirs)
        fv = eval_total(tot, dirs)
        keys = set(q) | set(fv)
        scale = max(max(abs(q.get(mk, 0)), abs(fv.get(mk, 0))) for mk in keys)
        worst = max(abs(q.get(mk, 0) - fv.get(mk, 0)) for mk in keys) / scale
        nz = sum(1 for mk in keys if abs(fv.get(mk, 0)) > 0)
        rows.append((lab, len(keys), nz, npts, float(worst), time.time() - t0))
    # parity failure: odd vertex (chi = +1), plain integral without source
    E, t = [(0, 1), (2, 1)], [Fr(2, 3), Fr(5, 4)]
    dirs = [dict(kind="real", fixed={0: Fr(1, 3), 2: Fr(1, 2)}, source={}, eta=(1, 1))]
    q, _ = quad_case(3, E, t, dirs, source_mode="plain")
    tot, _, _ = formula_total(3, E, t, dirs)
    fv = eval_total(tot, dirs)
    neg = max(abs(q.get(mk, 0) - fv.get(mk, 0)) for mk in set(q) | set(fv))
    # closed form: int_0^inf of top coefficient = -(erf(u0/sqrt t0) + erf(u2/sqrt t1)) on the 0-form ... report value
    return rows, (float(neg), {mk: complex(v) for mk, v in q.items()}, chi(3, E, (1, 1), 1))


# ------------------------------------------------------------------ random cases
def rq(rng, lo=-4, hi=4, den=3):
    return Fr(rng.randint(lo, hi), rng.randint(1, den))


def random_case(rng, Nmax=6):
    while True:
        nv = rng.randint(2, 5)
        N = rng.randint(max(nv - 1, 2), min(nv + 2, Nmax))
        edges = [tuple(rng.sample(range(nv), 2)) for _ in range(N)]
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
    nb = 2 if (D >= 2 and N <= 4 and rng.random() < 0.3) else 1
    bdry = set(rng.sample(range(D), nb))
    dirs = []
    for a in range(D):
        if a in bdry:
            k = rng.choice([0, 0] + list(range(1, nv)))
            F = rng.sample(range(nv), k)
            fixed = {v: (Fr(0) if rng.random() < 0.25 else Fr(rng.randint(0, 6), rng.randint(1, 3))) for v in F}
            if rng.random() < 0.75:
                h = rng.choice([1, -1])
                eta = (h,) * N
            else:
                eta = tuple(rng.choice([1, -1]) for _ in range(N))
            I = [v for v in range(nv) if v not in fixed]
            src = {}
            for v in I:
                x = rq(rng)
                if chi(nv, edges, eta, v) > 0 and x == 0:
                    x = Fr(1, 2)
                if x:
                    src[v] = x
            dirs.append(dict(kind="real", fixed=fixed, source=src, eta=eta))
            continue
        kind = rng.choice(["real", "hol"])
        k = rng.randint(1, nv - 1)
        F = rng.sample(range(nv), k)
        if kind == "real":
            fixed = {v: rq(rng) for v in F}
            src = {v: rq(rng) for v in range(nv) if v not in F and rng.random() < 0.7}
            dirs.append(dict(kind="real", fixed=fixed, source=src, eta=None))
        else:
            fixed = {}
            for v in F:
                z = QI(rq(rng), rq(rng))
                fixed[v] = (z, QI(z.re, -z.im))
            src = {v: QI(rq(rng), rq(rng)) for v in range(nv) if v not in F and rng.random() < 0.7}
            anti = {v: QI(rq(rng), rq(rng)) for v in range(nv) if v not in F and rng.random() < 0.5}
            dirs.append(dict(kind="hol", fixed=fixed, source=src, anti=anti, eta=None))
    t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]
    return nv, edges, t, dirs


def describe(nv, edges, dirs):
    s = []
    for d in dirs:
        if d.get("eta") is None:
            s.append(d["kind"][0] + "%d" % len(d["fixed"]))
        else:
            e = d["eta"]
            bc = "N" if all(x > 0 for x in e) else ("D" if all(x < 0 for x in e) else "M")
            s.append("b" + bc + "%d" % len(d["fixed"]))
    return "nv=%d N=%d [%s]" % (nv, len(edges), " ".join(s))


def chk2(ntrials, rng, log):
    stats = dict(n=0, r1=0, r2=0, resid=0, terms=0, D=0, N=0, Fz=0, F0=0, mixed=0, corner=0, hol=0,
                 m0=0, nonuni=0, neg_bc=0, neg_uni=0, neg_uni_eligible=0, neg_chi=0, neg_chi_eligible=0,
                 neg_plain=0, neg_plain_eligible=0, neg_half=0, rev=0, rev_n=0, sigmas=0)
    stats["trivial"] = 0
    for trial in range(ntrials):
        t0 = time.time()
        while True:
            nv, E, t, dirs = random_case(rng)
            N = len(E)
            fo, fper, nonuni = formula_total(nv, E, t, dirs)
            if fo:
                break
            stats["trivial"] += 1
            r1, resid, _ = route1_total(nv, E, t, dirs)
            assert not r1 and resid == 0, "formula = 0 but route 1 != 0"
        r1, resid, r1per = route1_total(nv, E, t, dirs)
        r2, r2per = route2_total(nv, E, t, dirs)
        ok1, ok2 = (r1 == fo), (r2 == fo)
        stats["n"] += 1
        stats["r1"] += ok1 and resid == 0
        stats["r2"] += ok2
        stats["resid"] += resid
        stats["terms"] += sum(len(v) for v in fo.values())
        stats["sigmas"] += len(fo)
        bd = [d for d in dirs if d.get("eta") is not None]
        stats["corner"] += len(bd) == 2
        stats["hol"] += any(d["kind"] == "hol" for d in dirs)
        stats["Fz"] += any(not d["fixed"] for d in bd)
        stats["F0"] += any(any(x == 0 for x in d["fixed"].values()) for d in bd)
        stats["mixed"] += any(len(set(d["eta"])) == 2 for d in bd)
        stats["Neu"] = stats.get("Neu", 0) + any(set(d["eta"]) == {1} for d in bd)
        stats["Dir"] = stats.get("Dir", 0) + any(set(d["eta"]) == {-1} for d in bd)
        stats["odd"] = stats.get("odd", 0) + any(chi(nv, E, d["eta"], v) > 0 for d in bd for v in range(nv)
                                                   if v not in d["fixed"])
        stats["m0"] += any(N == sum(1 for v in range(nv) if v not in d["fixed"]) for d in bd)
        stats["nonuni"] += nonuni > 0
        # negative controls
        fb, fbper, _ = formula_total(nv, E, t, dirs, "bc_swap")
        first = next(a for a, d in enumerate(dirs) if d.get("eta") is not None)
        if fbper[first] != fper[first]:
            stats["neg_bc_eligible"] = stats.get("neg_bc_eligible", 0) + 1
            stats["neg_bc"] += fb != r1
        fu, _, _ = formula_total(nv, E, t, dirs, "unimodular")
        if nonuni:
            stats["neg_uni_eligible"] += 1
            stats["neg_uni"] += fu != r1
        fh, _, _ = formula_total(nv, E, t, dirs, "no_half")
        stats["neg_half"] += fh != r1
        elig = any(chi_wrong(nv, E, d["eta"], v) != chi(nv, E, d["eta"], v)
                   for d in bd for v in range(nv) if v not in d["fixed"])
        if elig:
            stats["neg_chi_eligible"] += 1
            rw, resw, _ = route1_total(nv, E, t, dirs, chi_rule=chi_wrong)
            stats["neg_chi"] += resw > 0 or rw != fo
        elig = any(d["source"] or any(chi(nv, E, d["eta"], v) > 0 for v in range(nv) if v not in d["fixed"])
                   for d in bd)
        if elig:
            stats["neg_plain_eligible"] += 1
            rp, resp, _ = route1_total(nv, E, t, dirs, source_mode="plain")
            stats["neg_plain"] += resp > 0 or rp != fo
        # edge reversal (chk 4)
        e0 = rng.randrange(N)
        E2 = list(E)
        E2[e0] = (E[e0][1], E[e0][0])
        dirs2 = [dict(d, eta=tuple(-x if i == e0 else x for i, x in enumerate(d["eta"]))) if d.get("eta") is not None
                 else d for d in dirs]
        fr, _, _ = formula_total(nv, E2, t, dirs2)
        sgn = -1 if len(dirs) & 1 else 1
        stats["rev_n"] += 1
        stats["rev"] += fr == {k_: {m: c * sgn for m, c in v.items()} for k_, v in fo.items()}
        print("   %3d %-34s r1=%s resid=%d r2=%s keys=%d terms=%d nonuni=%d  %.1fs" %
              (trial, describe(nv, E, dirs), ok1, resid, ok2, len(fo), sum(len(v) for v in fo.values()),
               nonuni, time.time() - t0), file=log, flush=True)
    return stats


# ------------------------------------------------------------------ [chk 3] signed incidence combinatorics
def predicted_minor(nv, edges, s, I, S):
    """|det B^s[S, I]| predicted: 0 or 2^c; c = number of components (on I) closed by an unbalanced cycle."""
    if len(S) != len(I):
        return None
    Iset = set(I)
    par = {v: v for v in I}

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    half = {v: 0 for v in I}
    full_edges = []
    for e in S:
        a, b = edges[e]
        ina, inb = a in Iset, b in Iset
        if ina and inb:
            full_edges.append(e)
            par[find(a)] = find(b)
        elif ina or inb:
            half[a if ina else b] += 1
        else:
            return 0
    comps = {}
    for v in I:
        comps.setdefault(find(v), []).append(v)
    c = 0
    for root, vs in comps.items():
        vset = set(vs)
        es = [e for e in full_edges if edges[e][0] in vset]
        h = sum(half[v] for v in vs)
        if len(es) + h != len(vs):
            return 0
        if h == 1:
            continue
        # unicyclic: find cycle by stripping leaves
        deg = {v: 0 for v in vs}
        for e in es:
            deg[edges[e][0]] += 1
            deg[edges[e][1]] += 1
        alive = set(es)
        changed = True
        while changed:
            changed = False
            for e in list(alive):
                a, b = edges[e]
                if deg[a] == 1 or deg[b] == 1:
                    alive.remove(e)
                    deg[a] -= 1
                    deg[b] -= 1
                    changed = True
        sign = 1
        for e in alive:
            sign *= s[e]
        if sign > 0:
            return 0
        c += 1
    return 2 ** c


def chk3(rng, ntrials=150):
    nmin, nminok, nrank, nrankok, ngram, nnonuni, ndet2, nfull = 0, 0, 0, 0, 0, 0, 0, 0
    for _ in range(ntrials):
        nv = rng.randint(2, 6)
        N = rng.randint(nv - 1, nv + 3)
        edges = [tuple(rng.sample(range(nv), 2)) for _ in range(N)]
        F = rng.sample(range(nv), rng.randint(0, nv - 1))
        I = [v for v in range(nv) if v not in F]
        s = tuple(rng.choice([1, -1]) for _ in range(N))
        B = signed_incidence(nv, edges, s)
        for S in combinations(range(N), len(I)):
            d = idet([[B[e][v] for v in I] for e in S]) if I else 1
            p = predicted_minor(nv, edges, s, I, S) if I else 1
            nmin += 1
            nminok += abs(d) == p
            ndet2 += abs(d) >= 2
        # rank criterion: B_I full column rank iff every component of Gamma missing F is unbalanced
        BtB = [[sum(B[e][v] * B[e][w] for e in range(N)) for w in I] for v in I]
        full = (idet(BtB) != 0) if I else True
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        for a, b in edges:
            par[f(a)] = f(b)
        comps = {}
        for v in range(nv):
            comps.setdefault(f(v), []).append(v)
        pred = True
        for vs in comps.values():
            if set(vs) & set(F):
                continue
            # balanced?  try a switching function by BFS
            zeta = {vs[0]: 1}
            stack, bal = [vs[0]], True
            while stack:
                x = stack.pop()
                for e, (a, b) in enumerate(edges):
                    if x in (a, b):
                        y = b if x == a else a
                        want = zeta[x] * s[e]
                        if y not in zeta:
                            zeta[y] = want
                            stack.append(y)
                        elif zeta[y] != want:
                            bal = False
            if bal:
                pred = False
        nrank += 1
        nrankok += pred == full
        if full and I:
            C = left_kernel(B, I, N)
            G = [[Fr(B[e][v]) for e in range(N)] for v in I] + C
            dG = fdet(G).re
            m = len(C)
            CC = [[sum(C[r][e] * C[q][e] for e in range(N)) for q in range(m)] for r in range(m)]
            ok = dG * dG == idet(BtB) * (fdet(CC).re if m else 1)
            ngram += ok
            nfull += 1
            nnonuni += abs(dG) != idet(BtB)
    return nmin, nminok, ndet2, nrank, nrankok, ngram, nfull, nnonuni


def main():
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 48
    nq = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    rng = random.Random(20261214)
    T0 = time.time()
    if nq:
        print("[chk 1] mpmath quadrature on [0,inf)^k / quarter plane, literal wedge, no unfolding (dps 15)")
        t1 = time.time()
        rows, neg = chk1(nq)
        for lab, nc, nz, npts, rel, dt in rows:
            print("   %-48s coeffs %2d (formula nonzero %2d)  points %6d  max|diff|/max|value| %.1e  %.0fs"
                  % (lab, nc, nz, npts, rel, dt))
        print("   parity failure (0->1<-2, Neumann, chi_1 = %+d, no source): formula = 0, quadrature max|value| = %.6f"
              % (neg[2], neg[0]))
        print("     quadrature coefficients (dt_0, dt_1, du_0, du_2): %s"
              % ", ".join("%.10f" % neg[1].get(m, 0).real for m in (1, 2, 4, 8)))
        print("   time chk1 %.1fs" % (time.time() - t1))
    if not ntr:
        print("time %.1fs" % (time.time() - T0))
        return
    print("[chk 2] exact identity route 1 (half-line, erf/endpoint cancellation) == route 2 (unfolded) == formula")
    t2 = time.time()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_boundary_cases.log"), "w") as log:
        st = chk2(ntr, rng, log)
    print("   random graphs: route1==formula %d/%d (non-cancelling erf/endpoint keys %d), route2==formula %d/%d"
          % (st["r1"], st["n"], st["resid"], st["r2"], st["n"]))
    print("   draws with formula = 0 (route 1 = 0 confirmed, not counted): %d" % st["trivial"])
    print("   coverage: %d form terms, %d (U,Phi) keys; Neumann dir %d, Dirichlet dir %d, per-edge mixed BC %d, "
          "odd vertex (chi=+1) %d, corners %d, hol %d," % (st["terms"], st["sigmas"], st["Neu"], st["Dir"], st["mixed"],
                                                          st["odd"], st["corner"], st["hol"]))
    print("             bdry dir without fixed vertex %d, fixed vertex on u=0 %d, m=0 bdry dir %d, "
          "non-unimodular sign pattern present %d" % (st["Fz"], st["F0"], st["m0"], st["nonuni"]))
    print("[chk 4] edge reversal (e, eta_e) -> (reversed, -eta_e): total * (-1)^D  %d/%d" % (st["rev"], st["rev_n"]))
    print("[chk 5] negative controls (count of failures = count of cases):")
    print("   BC weight swapped (N<->D in w(s), first bdry dir) fail %d/%d (cases where the weights change the term)"
          % (st["neg_bc"], st.get("neg_bc_eligible", 0)))
    print("   unimodular normalization (eps=+-1, U=det CtC^T)   fail %d/%d (cases with non-unimodular pattern)"
          % (st["neg_uni"], st["neg_uni_eligible"]))
    print("   parity rule without (-1)^{out(v)}                 fail %d/%d (cases where the rules differ)"
          % (st["neg_chi"], st["neg_chi_eligible"]))
    print("   plain sources e^{2i kappa u} (no projection)      fail %d/%d (cases with kappa != 0 or odd vertex)"
          % (st["neg_plain"], st["neg_plain_eligible"]))
    print("   missing 2^{-k}                                    fail %d/%d" % (st["neg_half"], st["n"]))
    print("   time chk2+4+5 %.1fs" % (time.time() - t2))
    t3 = time.time()
    nmin, nminok, ndet2, nrank, nrankok, ngram, nfull, nnonuni = chk3(rng)
    print("[chk 3] |det B^s[S,I]| == predicted 2^c / 0: %d/%d minors (%d with |det| >= 2); rank criterion %d/%d;"
          % (nminok, nmin, ndet2, nrankok, nrank))
    print("        Gram (det G)^2 = det(B^TB) det(CC^T) %d/%d full-rank cases, |det G| != det(B^TB) in %d"
          % (ngram, nfull, nnonuni))
    print("   time chk3 %.1fs" % (time.time() - t3))
    print("time %.1fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
