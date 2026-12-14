r"""Half-space fiber integrals of image-propagator forms (BOUNDARY.md).  No htk import.
From ../defects/posspace.py (imported unchanged): Gaussian rationals QI, exact determinants, exterior algebra.

Graph: vertices 0..nv-1, edges[e] = (e0, e1).  Signed incidence  B^s[e][v] = delta(v,e0) - s_e delta(v,e1).
Direction spec (dict):  kind 'real' | 'hol';  fixed {v: X_v} (hol: (z, zbar));  source {v: kappa_v | lambda_v};
anti {v: mu_v} (hol);  eta None (full line) or tuple of +-1 per edge (boundary direction, real only;
+1 Neumann, -1 Dirichlet).  Boundary direction: integrated u_v in [0, inf); direction factor of P_e
    P(x^+_e) + eta_e P(x^-_e),     P(x) = t^{-1/2} e^{-x^2/t} (dx - (x/t) dt),     x^s_e = (B^s u)_e ;
source  prod_v (e^{2i kappa_v u_v} - chi_v e^{-2i kappa_v u_v})/2,   chi_v = (-1)^{out(v)} prod_{e at v} eta_e
(chi_rule / source_mode switch the projection for negative controls).

route 1  halfline_direction : literal top-[du_I] coefficient of the image product (no minors, no C), integrated
         over [0, inf) one vertex at a time; each one-variable integral is split exactly as
             int_0^inf u^n e^{-a u^2 + b u} du/sqrt(pi) = (1/2) full line + erf part + endpoint part,
         erf and endpoint parts are accumulated symbolically (keys: erf argument / exponent) and must cancel.
route 2  full_direction     : posspace construction (sequential elimination, edge-space Isserlis, incidence
         minors det B[S^c, I]) for an arbitrary integer incidence matrix B, full line.
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "defects"))
from posspace import QI, I_UNIT, fdet, idet, wedge, form_add, hafnian, _sign_merge  # noqa: E402


def signed_incidence(nv, edges, s):
    return [[(1 if v == a else 0) - (s[e] if v == b else 0) for v in range(nv)] for e, (a, b) in enumerate(edges)]


def chi(nv, edges, eta, v):
    out = sum(1 for a, b in edges if a == v)
    c = -1 if out & 1 else 1
    for e, (a, b) in enumerate(edges):
        if v in (a, b):
            c *= eta[e]
    return c


def chi_wrong(nv, edges, eta, v):
    """negative control: parity rule without the orientation factor (-1)^{out(v)}."""
    c = 1
    for e, (a, b) in enumerate(edges):
        if v in (a, b):
            c *= eta[e]
    return c


def weight(s, eta):
    w = 1
    for se, he in zip(s, eta):
        if se < 0:
            w *= he
    return w


# ------------------------------------------------------------------ polynomials with form coefficients
# fpoly: dict (mask, mono) -> QI ; spoly: dict mono -> QI ; mono = tuple of exponents (length k)
def _madd(m1, m2):
    return tuple(x + y for x, y in zip(m1, m2))


def sp_mul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = _madd(m1, m2)
            out[m] = out.get(m, QI(0)) + c1 * c2
    return {m: c for m, c in out.items() if c}


def fp_scale(fp, sp):
    out = {}
    for (mask, m1), c1 in fp.items():
        for m2, c2 in sp.items():
            key = (mask, _madd(m1, m2))
            out[key] = out.get(key, QI(0)) + c1 * c2
    return {k: c for k, c in out.items() if c}


def fp_add(acc, fp, c=1):
    for k, v in fp.items():
        acc[k] = acc.get(k, QI(0)) + v * c
    return acc


def fp_clean(fp):
    return {k: v for k, v in fp.items() if v}


# ------------------------------------------------------------------ literal top coefficient
def literal_top(B, t, I, F, ufix, fbit, N):
    """coefficient of [du_I] ^ omega in  wedge_e theta_e,  theta_e = sum_v B_ev du_v - (B_e u / t_e) dt_e,
    u_I symbolic, u_F = ufix.  Returns fpoly over masks of (dt_e: bit e, du_f: bit fbit[f])."""
    k = len(I)
    pos = {v: i for i, v in enumerate(I)}
    ibase = 1 + max([N - 1] + list(fbit.values()))
    Imask = sum(1 << (ibase + i) for i in range(k))
    zero = (0,) * k
    state = {(0, zero): QI(1)}
    for e in range(N):
        terms = []
        for v in I:
            if B[e][v]:
                terms.append((1 << (ibase + pos[v]), zero, QI(B[e][v])))
        for f in F:
            if B[e][f]:
                terms.append((1 << fbit[f], zero, QI(B[e][f])))
        g = Fr(1) / Fr(t[e])
        const = sum((QI(B[e][f]) * QI.of(ufix[f]) for f in F), QI(0))
        if const:
            terms.append((1 << e, zero, -const * g))
        for v in I:
            if B[e][v]:
                mono = tuple(1 if i == pos[v] else 0 for i in range(k))
                terms.append((1 << e, mono, QI(-B[e][v] * g)))
        new = {}
        left = N - e - 1
        for (mask, mono), c in state.items():
            for tm, tmono, tc in terms:
                if mask & tm:
                    continue
                nm = mask | tm
                if k - bin(nm & Imask).count("1") > left:
                    continue
                key = (nm, _madd(mono, tmono))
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
    return fp_clean(out)


# ------------------------------------------------------------------ one-variable half-line integral
def _dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def _bpoly_mul(p, q):
    out = [QI(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] = out[i + j] + x * y
    return out


def _half_parts(n, a):
    """polynomials in beta (coefficient lists):  g_n (full-line part, times a^{-1/2} e^{b^2/4a}),
    h_n (endpoint part, times pi^{-1/2} e^{rest}) for  int_0^inf u^n e^{-a u^2 + b u} du / sqrt(pi)
      = (1/2) a^{-1/2} e^{b^2/4a} g_n(beta) (1 + erf(beta sqrt a)) + pi^{-1/2} h_n(beta),  beta = b/(2a)."""
    a = Fr(a)
    g = [QI(0)] * (n + 1)
    for j in range(0, n + 1, 2):
        g[n - j] = g[n - j] + QI(comb(n, j) * Fr(_dfact(j - 1)) / (2 * a) ** (j // 2))
    r = {}
    for j in range(n + 1):
        if j % 2 == 0:
            if j == 0:
                r[0] = [QI(0)]
            else:
                p = [QI(0)] * j
                p[j - 1] = QI(-1 / (2 * a))
                prev = r[j - 2] + [QI(0)] * (j - len(r[j - 2]))
                r[j] = [x + QI(Fr(j - 1) / (2 * a)) * y for x, y in zip(p, prev)]
        else:
            if j == 1:
                r[1] = [QI(1 / (2 * a))]
            else:
                p = [QI(0)] * j
                p[j - 1] = QI(1 / (2 * a))
                prev = r[j - 2] + [QI(0)] * (j - len(r[j - 2]))
                r[j] = [x + QI(Fr(j - 1) / (2 * a)) * y for x, y in zip(p, prev)]
    h = [QI(0)] * (n + 1)
    for j in range(n + 1):
        mon = [QI(0)] * (n - j) + [QI(comb(n, j))]
        pr = _bpoly_mul(mon, r[j])
        for i, x in enumerate(pr):
            if i <= n:
                h[i] = h[i] + x
            else:
                assert not x
    return g, h


def _canon_lin(const, lin):
    """canonical sign of a linear form (lin..., const): first nonzero entry positive (re, then im)."""
    seq = list(lin) + [const]
    for x in seq:
        if x:
            pos = x.re > 0 or (x.re == 0 and x.im > 0)
            return (1 if pos else -1)
    return 0


def _key_exp(Q, L, c, R):
    k = len(L)
    return (tuple(Q[i][j] for i in range(k) for j in range(i, k)), tuple(L), c, R)


def halfline_direction(nv, edges, t, d, fbit, chi_rule=chi, source_mode="projected"):
    """route 1 for one boundary direction d (kind 'real', d['eta'] set).
    Returns (result, residue): result dict (U, expo) -> form {mask: QI} (coefficient of [du_I] ^ form,
    the integral carrying U^{-1/2} e^{expo}); residue = number of non-cancelling erf/endpoint keys."""
    N = len(edges)
    eta = d["eta"]
    fixed, src = d["fixed"], d["source"]
    I = [v for v in range(nv) if v not in fixed]
    F = [v for v in range(nv) if v in fixed]
    k = len(I)
    pos = {v: i for i, v in enumerate(I)}
    chis = {v: chi_rule(nv, edges, eta, v) for v in I}
    Rt = Fr(1)
    for x in t:
        Rt *= Fr(x)
    terms = {}
    for s in product((1, -1), repeat=N):
        w = weight(s, eta)
        B = signed_incidence(nv, edges, s)
        top = literal_top(B, t, I, F, fixed, fbit, N)
        if not top:
            continue
        Q = [[sum((Fr(B[e][v] * B[e][u]) / Fr(t[e]) for e in range(N)), Fr(0)) for u in I] for v in I]
        sh = [sum((QI(B[e][f]) * QI.of(fixed[f]) for f in F), QI(0)) for e in range(N)]
        L0 = [sum((-2 * sh[e] * QI(Fr(B[e][v]) / Fr(t[e])) for e in range(N)), QI(0)) for v in I]
        c0 = -sum((sh[e] * sh[e] / Fr(t[e]) for e in range(N)), QI(0))
        rhos = product((1, -1), repeat=k) if source_mode in ("projected", "cos") else [(1,) * k]
        for rho in rhos:
            coef = QI(w)
            L = list(L0)
            for i, v in enumerate(I):
                kap = QI.of(src.get(v, 0))
                L[i] = L[i] + 2 * I_UNIT * kap * rho[i]
                if source_mode == "projected":
                    coef = coef * Fr(1, 2) * (1 if rho[i] > 0 else -chis[v])
                elif source_mode == "cos":
                    coef = coef * Fr(1, 2)
            key = _key_exp(Q, L, c0, Rt)
            acc = terms.setdefault(key, {})
            fp_add(acc, top, coef)
    terms = {kk: fp_clean(v) for kk, v in terms.items()}
    residue = 0
    for i in range(k):
        newG, accE, accB = {}, {}, {}
        for (Qt, Lt, c, R), fp in terms.items():
            if not fp:
                continue
            Q = [[Fr(0)] * k for _ in range(k)]
            idx = 0
            for p in range(k):
                for q in range(p, k):
                    Q[p][q] = Q[q][p] = Qt[idx]
                    idx += 1
            L = list(Lt)
            a = Q[i][i]
            assert a > 0
            bconst = L[i]
            beta_c = bconst / (2 * a)
            beta_l = [QI(-Q[i][j] / a) if j != i else QI(0) for j in range(k)]
            zero = (0,) * k
            beta = {zero: beta_c} if beta_c else {}
            for j in range(k):
                if beta_l[j]:
                    beta[tuple(1 if q == j else 0 for q in range(k))] = beta_l[j]
            # rest (u_i = 0) and completed square
            Qr = [[Q[p][q] if i not in (p, q) else Fr(0) for q in range(k)] for p in range(k)]
            Lr = [L[p] if p != i else QI(0) for p in range(k)]
            Qg = [[Qr[p][q] - (Q[i][p] * Q[i][q] / a if i not in (p, q) else 0) for q in range(k)] for p in range(k)]
            Lg = [Lr[p] - (bconst * Q[i][p] / a if p != i else QI(0)) for p in range(k)]
            cg = c + bconst * bconst / (4 * a)
            keyG = _key_exp(Qg, Lg, cg, R * a)
            keyB = _key_exp(Qr, Lr, c, R)
            sgn = _canon_lin(beta_c, beta_l)
            keyE = (keyG, tuple(x * sgn for x in beta_l), beta_c * sgn, a) if sgn else None
            # group by power of u_i
            byn = {}
            for (mask, mono), cf in fp.items():
                n = mono[i]
                m2 = tuple(0 if q == i else mono[q] for q in range(k))
                byn.setdefault(n, {})[(mask, m2)] = cf
            bpow = [{zero: QI(1)}]
            for n_ in range(max(byn) + 1):
                bpow.append(sp_mul(bpow[-1], beta) if beta else {})
            for n, pn in byn.items():
                g, h = _half_parts(n, a)
                gp, hp = {}, {}
                for j, cj in enumerate(g):
                    if cj:
                        for mm, cc in bpow[j].items():
                            gp[mm] = gp.get(mm, QI(0)) + cj * cc
                for j, cj in enumerate(h):
                    if cj:
                        for mm, cc in bpow[j].items():
                            hp[mm] = hp.get(mm, QI(0)) + cj * cc
                gp = {mm: cc for mm, cc in gp.items() if cc}
                hp = {mm: cc for mm, cc in hp.items() if cc}
                half = fp_scale(pn, gp)
                fp_add(newG.setdefault(keyG, {}), half, Fr(1, 2))
                if keyE is not None:
                    fp_add(accE.setdefault(keyE, {}), half, Fr(sgn, 2))
                fp_add(accB.setdefault(keyB, {}), fp_scale(pn, hp))
        for acc in (accE, accB):
            for kk, v in acc.items():
                if fp_clean(v):
                    residue += 1
        terms = {kk: fp_clean(v) for kk, v in newG.items()}
    out = {}
    for (Qt, Lt, c, R), fp in terms.items():
        if not fp:
            continue
        form = {}
        for (mask, mono), cf in fp.items():
            assert not any(mono)
            form[mask] = form.get(mask, QI(0)) + cf
        acc = out.setdefault((R, c), {})
        for mask, cf in form.items():
            acc[mask] = acc.get(mask, QI(0)) + cf
    out = {kk: {m: c for m, c in v.items() if c} for kk, v in out.items()}
    return {kk: v for kk, v in out.items() if v}, residue


# ------------------------------------------------------------------ route 2: full line, arbitrary incidence
def _eliminate_B(kind, nv, B, t, fixed, source, anti=None):
    """posspace._eliminate with Lambda = B^T t^{-1} B and J_e = (B X)_e / t_e for an integer matrix B."""
    N = len(B)
    I = [v for v in range(nv) if v not in fixed]
    Lam = [[sum((Fr(B[e][v] * B[e][w]) / Fr(t[e]) for e in range(N)), Fr(0)) for w in range(nv)] for v in range(nv)]
    pos = {v: i for i, v in enumerate(I)}
    M = [[QI(Lam[v][w]) for w in I] for v in I]
    if kind == "hol":
        zf = {v: QI.of(fixed[v][0]) for v in fixed}
        zbf = {v: QI.of(fixed[v][1]) for v in fixed}
        alpha = [QI.of(source.get(v, 0)) - sum((Lam[v][f] * zbf[f] for f in fixed), QI(0)) for v in I]
        anti = anti or {}
        beta = [QI.of(anti.get(v, 0)) - sum((zf[f] * Lam[f][v] for f in fixed), QI(0)) for v in I]
        c = -sum((zf[f] * Lam[f][g] * zbf[g] for f in fixed for g in fixed), QI(0))
        Xv = {v: ({('x', pos[v]): QI(1)} if v in pos else {'c': zbf[v]}) for v in range(nv)}
    else:
        uf = {v: QI.of(fixed[v]) for v in fixed}
        bvec = [I_UNIT * QI.of(source.get(v, 0)) - sum((Lam[v][f] * uf[f] for f in fixed), QI(0)) for v in I]
        c = -sum((uf[f] * Lam[f][g] * uf[g] for f in fixed for g in fixed), QI(0))
        Xv = {v: ({('x', pos[v]): QI(1)} if v in pos else {'c': uf[v]}) for v in range(nv)}
    J = []
    for e in range(N):
        f = {}
        for v in range(nv):
            if B[e][v]:
                for kk, val in Xv[v].items():
                    f[kk] = f.get(kk, QI(0)) + val * Fr(B[e][v]) / Fr(t[e])
        J.append(f)
    pivots = []
    alive = list(range(len(I)))
    for k in range(len(I)):
        alive.remove(k)
        Mkk = M[k][k]
        pivots.append(Mkk.re)
        if kind == "hol":
            sub = {('x', j): -M[k][j] / Mkk for j in alive}
            sub['c'] = alpha[k] / Mkk
            c = c + alpha[k] * beta[k] / Mkk
            na = [alpha[i] - alpha[k] * M[i][k] / Mkk for i in range(len(I))]
            nb = [beta[j] - beta[k] * M[k][j] / Mkk for j in range(len(I))]
            alpha, beta = na, nb
        else:
            sub = {('x', j): -M[k][j] / Mkk for j in alive}
            sub['c'] = bvec[k] / Mkk
            sub[('eta', k)] = QI(1)
            c = c + bvec[k] * bvec[k] / Mkk
            bvec = [bvec[j] - M[j][k] * bvec[k] / Mkk for j in range(len(I))]
        M = [[M[i][j] - M[i][k] * M[k][j] / Mkk for j in range(len(I))] for i in range(len(I))]
        for f in J:
            if ('x', k) in f:
                coef = f.pop(('x', k))
                for kk, val in sub.items():
                    f[kk] = f.get(kk, QI(0)) + coef * val
    mean = [f.get('c', QI(0)) for f in J]
    cov = None
    if kind == "real":
        cov = [[sum(((J[e].get(('eta', k), QI(0)) * J[f].get(('eta', k), QI(0))).re / (2 * pivots[k])
                     for k in range(len(I))), Fr(0)) for f in range(N)] for e in range(N)]
    return mean, cov, pivots, c


def full_direction(nv, B, t, d, fbit):
    """route 2, one direction, full line: returns (form xi, U = prod t * prod pivots, expo); xi = coefficient
    of [dX_I] ^ xi (incidence minors det B[S^c, I], edge-space Isserlis).  None if B_I is rank deficient."""
    N = len(B)
    kind, fixed, source = d["kind"], d["fixed"], d["source"]
    I = [v for v in range(nv) if v not in fixed]
    F = [v for v in range(nv) if v in fixed]
    if I and idet([[sum(B[e][v] * B[e][w] for e in range(N)) for w in I] for v in I]) == 0:
        return None
    mean, cov, piv, c = _eliminate_B(kind, nv, B, t, fixed, source, d.get("anti"))
    U = Fr(1)
    for x in t:
        U *= Fr(x)
    for p in piv:
        U *= p
    m = N - len(I)
    ce = []
    for e in range(N):
        f1 = {1 << e: -mean[e]}
        for f in F:
            if B[e][f]:
                f1[1 << fbit[f]] = f1.get(1 << fbit[f], QI(0)) + QI(B[e][f])
        ce.append({k: v for k, v in f1.items() if v})
    xi = {}
    for S in combinations(range(N), m):
        Sc = [e for e in range(N) if e not in S]
        dd = idet([[B[e][v] for v in I] for e in Sc]) if I else 1
        if not dd:
            continue
        sg = sum(1 for e in S for f in Sc if f > e)
        dd = -dd if sg & 1 else dd
        Ps = [()] if kind == "hol" else [P for r in range(0, m + 1, 2) for P in combinations(S, r)]
        for P in Ps:
            h = hafnian(cov, list(P)) if P else QI(1)
            if not h:
                continue
            fm = {0: QI(1)}
            for e in S:
                fm = wedge(fm, {1 << e: QI(1)} if e in P else ce[e])
                if not fm:
                    break
            xi = form_add(xi, fm, h * dd)
    return xi, U, c


# ------------------------------------------------------------------ bits, totals
def assign_bits(nv, N, dirs):
    bits, b = [], N
    for d in dirs:
        F = [v for v in range(nv) if v in d["fixed"]]
        bits.append({f: b + j for j, f in enumerate(F)})
        b += len(F)
    return bits


def reorder_sign(N, dirs, nv):
    D = len(dirs)
    ms = [N - sum(1 for v in range(nv) if v not in d["fixed"]) for d in dirs]
    Is = [sum(1 for v in range(nv) if v not in d["fixed"]) for d in dirs]
    s = comb(N, 2) * comb(D, 2) + sum(ms[a] * Is[b] for a in range(D) for b in range(a + 1, D))
    return -1 if s & 1 else 1


def combine(per_dir, sign):
    """per_dir: list of dicts (U_a, expo_a) -> form.  Returns dict (tuple U, expo) -> form of
    sign * wedge_a (sum_keys form_a)."""
    tot = {((), QI(0)): {0: QI(sign)}}
    for dd in per_dir:
        new = {}
        for (Us, ex), f in tot.items():
            for (U, ea), g in dd.items():
                key = (Us + (U,), ex + ea)
                acc = new.setdefault(key, {})
                for m, c in wedge(f, g).items():
                    acc[m] = acc.get(m, QI(0)) + c
        tot = {k: {m: c for m, c in v.items() if c} for k, v in new.items()}
        tot = {k: v for k, v in tot.items() if v}
    return tot


def route1_total(nv, edges, t, dirs, **kw):
    """route 1: boundary directions by halfline_direction, full-line directions by full_direction."""
    N = len(edges)
    bits = assign_bits(nv, N, dirs)
    per, resid = [], 0
    for d, fb in zip(dirs, bits):
        if d.get("eta") is not None:
            r, res = halfline_direction(nv, edges, t, d, fb, **kw)
            resid += res
            per.append(r)
        else:
            out = full_direction(nv, signed_incidence(nv, edges, [1] * N), t, d, fb)
            per.append({} if out is None else {(out[1], out[2]): out[0]})
    return combine(per, reorder_sign(N, dirs, nv)), resid, per


def route2_total(nv, edges, t, dirs):
    """route 2: unfolding in the integration only: 2^{-|I|} sum_s w(s) (full-line integral with B^s)."""
    N = len(edges)
    bits = assign_bits(nv, N, dirs)
    per = []
    for d, fb in zip(dirs, bits):
        acc = {}
        sig = list(product((1, -1), repeat=N)) if d.get("eta") is not None else [(1,) * N]
        k = sum(1 for v in range(nv) if v not in d["fixed"])
        for s in sig:
            out = full_direction(nv, signed_incidence(nv, edges, s), t, d, fb)
            if out is None:
                continue
            xi, U, c = out
            w = Fr(weight(s, d["eta"]), 2 ** k) if d.get("eta") is not None else Fr(1)
            a = acc.setdefault((U, c), {})
            for m, v in xi.items():
                a[m] = a.get(m, QI(0)) + v * w
        acc = {kk: {m: c for m, c in v.items() if c} for kk, v in acc.items()}
        per.append({kk: v for kk, v in acc.items() if v})
    return combine(per, reorder_sign(N, dirs, nv)), per
