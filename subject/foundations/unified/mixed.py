r"""Mixed graphs: bulk, defect (fixed) and boundary vertices together, with sources, current words and momenta.
UNIFIED.md section 1.  No htk import.

Imported unchanged: ../boundary/halfspace.py (route 1: literal half-line integration; route 2: unfolded full-line
elimination with incidence minors), ../boundary/check_boundary.py (left_kernel), ../defects/check_defect.py
(finv, mat, pfaffian_wick), ../defects/posspace.py (QI, exterior algebra).

Direction spec (dict, as halfspace.py): kind 'real' | 'hol'; fixed {v: X_v} (hol: (z, zbar)); source {v: kappa_v | lambda_v};
anti {v: mu_v} (hol); eta None (full line) or tuple of +-1 per edge (boundary direction, real only).
Word: words[a] = {e: p} for hol directions a:  prod_e (J^a_e)^p,  J^a_e = (B zbar^a)_e / t_e  (position-space current).

formula_mixed : Theorem thm:unified (i):  2^{-k} sum_{sigma in Sigma} w_eta(sigma) varsigma^sigma prod_a (U^sigma_a)^{-w_a}
                e^{Phi^sigma} prod_{e,a hol} (Jbar^a_e)^{m_{e,a}} G^sigma_0 ^ ... ^ G^sigma_{D-1}   (C, M, eps, A^{-1})
route1_mixed  : boundary directions by halfspace.halfline_direction (literal top coefficient, exact half-line integrals,
                erf/endpoint cancellation), full-line directions by sequential one-vertex elimination; word = polynomial in
                the eliminated currents (hol: one-variable rule  int zbar^n e^{-a z zbar + alpha z + beta zbar} = a^{-1}
                (alpha/a)^n e^{alpha beta/a})
route2_mixed  : unfolding 2^{-k} sum_s w(s) (full-line elimination with B^s) in every boundary direction
Results: dict (tuple U_a, total exponent) -> form {bitmask: QI}; bits: dt_e -> e, dX^a_f -> N + ... (assign_bits).
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import product, combinations
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "boundary"))
sys.path.insert(0, os.path.join(HERE, "..", "defects"))
from halfspace import (QI, I_UNIT, fdet, idet, wedge, form_add, signed_incidence, chi, chi_wrong, weight,  # noqa: E402
                       assign_bits, reorder_sign, combine, halfline_direction, full_direction, _eliminate_B)
from check_boundary import left_kernel  # noqa: E402
from check_defect import finv, mat, pfaffian_wick  # noqa: E402


# ------------------------------------------------------------------ small helpers
def qpow(x, p):
    r = QI(1)
    for _ in range(p):
        r = r * x
    return r


def word_value(J, word, sign=1):
    r = QI(1)
    for e, p in word.items():
        r = r * qpow(J[e] * sign, p)
    return r


def scale_form(f, c):
    return {k: v * c for k, v in f.items() if v * c}


def total_degree(nv, N, dirs):
    return sum(N - sum(1 for v in range(nv) if v not in d["fixed"]) for d in dirs)


# ------------------------------------------------------------------ formula, one direction (Definition 4.3 with B -> B^s)
def formula_direction_w(nv, B, t, d, fbit, variant="true"):
    """check_boundary.formula_direction with the mean current Jbar returned (word factor).
    variant 'unimodular': eps = sign det G, U = det(C t C^T) (DEFECT normalization); 'word_nofix': Jbar without
    the fixed-vertex term (B_f + B_b E) X_f (returned as Jw)."""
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
    pot, potw = {}, {}
    for k_, v in enumerate(I):
        a1 = sum((Ainv[k_][j] * sig[j] for j in range(len(I))), QI(0))
        pot[v] = a1 + sum((E[k_][j] * Xb[j] for j in range(len(F))), QI(0))
        potw[v] = a1
    for j, f in enumerate(F):
        pot[f] = Xb[j]
        potw[f] = QI(0)
    Jbar = [sum((pot[v] * Fr(B[e][v]) for v in range(nv) if B[e][v]), QI(0)) / Fr(t[e]) for e in range(N)]
    Jw = [sum((potw[v] * Fr(B[e][v]) for v in range(nv) if B[e][v]), QI(0)) / Fr(t[e]) for e in range(N)]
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
    return dict(form=Gform, eps=eps, U=U, expo=expo, m=m, I=len(I), unimod=(abs(detG) == dBtB), Jbar=Jbar, Jw=Jw,
                C=C, M=Mm)


def reorder_sign_variant(N, dirs, nv, variant):
    if variant != "no_cross_sign":
        return reorder_sign(N, dirs, nv)
    D = len(dirs)
    return -1 if (comb(N, 2) * comb(D, 2)) & 1 else 1


def formula_mixed(nv, edges, t, dirs, words=None, variant="true"):
    """Theorem thm:unified (i).  variants (negative controls): bc_swap (eta -> -eta in the first boundary direction),
    unimodular, no_half (2^{-k} omitted), k_all (2^{-k} with k = all integrated coordinates), no_cross_sign
    (reordering sign without sum_{a<a'} m_a |V^{a'}_b|), word_nofix (word with Jbar minus the X_f term),
    word_neg (word with -Jbar)."""
    N = len(edges)
    words = words or {}
    bits = assign_bits(nv, N, dirs)
    per, nonuni = [], 0
    first = next((a for a, d in enumerate(dirs) if d.get("eta") is not None), None)
    kall = sum(sum(1 for v in range(nv) if v not in d["fixed"]) for d in dirs)
    for a_, (d, fb) in enumerate(zip(dirs, bits)):
        eta = d.get("eta")
        k = sum(1 for v in range(nv) if v not in d["fixed"])
        sigs = list(product((1, -1), repeat=N)) if eta is not None else [(1,) * N]
        acc = {}
        for s in sigs:
            out = formula_direction_w(nv, signed_incidence(nv, edges, s), t, d, fb,
                                      "unimodular" if variant == "unimodular" else "true")
            if out is None:
                continue
            nonuni += not out["unimod"]
            if eta is None:
                fac = Fr(1)
            else:
                w = weight(s, [-h for h in eta]) if (variant == "bc_swap" and a_ == first) else weight(s, eta)
                if variant == "no_half":
                    fac = Fr(w)
                elif variant == "k_all":
                    fac = Fr(w, 2 ** kall) if a_ == first else Fr(w)
                else:
                    fac = Fr(w, 2 ** k)
            wf = QI(1)
            if d["kind"] == "hol" and words.get(a_):
                if variant == "word_nofix":
                    wf = word_value(out["Jw"], words[a_])
                elif variant == "word_neg":
                    wf = word_value(out["Jbar"], words[a_], -1)
                else:
                    wf = word_value(out["Jbar"], words[a_])
            if not wf:
                continue
            key = (out["U"], out["expo"])
            acc_k = acc.setdefault(key, {})
            for msk, c in out["form"].items():
                acc_k[msk] = acc_k.get(msk, QI(0)) + c * out["eps"] * fac * wf
        acc = {kk: {msk: c for msk, c in v.items() if c} for kk, v in acc.items()}
        per.append({kk: v for kk, v in acc.items() if v})
    return combine(per, reorder_sign_variant(N, dirs, nv, variant)), per, nonuni


# ------------------------------------------------------------------ independent routes with words
def _full_with_word(nv, B, t, d, fb, word):
    out = full_direction(nv, B, t, d, fb)
    if out is None:
        return None
    xi, U, c = out
    if d["kind"] == "hol" and word:
        mean, _, _, _ = _eliminate_B("hol", nv, B, t, d["fixed"], d["source"], d.get("anti"))
        wf = word_value(mean, word)
        xi = scale_form(xi, wf)
    return xi, U, c


def route1_mixed(nv, edges, t, dirs, words=None, **kw):
    N = len(edges)
    words = words or {}
    bits = assign_bits(nv, N, dirs)
    per, resid = [], 0
    for a_, (d, fb) in enumerate(zip(dirs, bits)):
        if d.get("eta") is not None:
            r, res = halfline_direction(nv, edges, t, d, fb, **kw)
            resid += res
            per.append(r)
        else:
            out = _full_with_word(nv, signed_incidence(nv, edges, [1] * N), t, d, fb, words.get(a_))
            per.append({} if (out is None or not out[0]) else {(out[1], out[2]): out[0]})
    return combine(per, reorder_sign(N, dirs, nv)), resid, per


def route2_mixed(nv, edges, t, dirs, words=None):
    N = len(edges)
    words = words or {}
    bits = assign_bits(nv, N, dirs)
    per = []
    for a_, (d, fb) in enumerate(zip(dirs, bits)):
        acc = {}
        sig = list(product((1, -1), repeat=N)) if d.get("eta") is not None else [(1,) * N]
        k = sum(1 for v in range(nv) if v not in d["fixed"])
        for s in sig:
            out = _full_with_word(nv, signed_incidence(nv, edges, s), t, d, fb, words.get(a_))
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


def nonzero(tot):
    return any(any(bool(c) for c in f.values()) for f in tot.values())


# ------------------------------------------------------------------ graph utilities
def connected(nv, edges, vs=None):
    vs = set(range(nv)) if vs is None else set(vs)
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for a, b in edges:
        if a in vs and b in vs:
            par[f(a)] = f(b)
    return len({f(v) for v in vs}) <= 1


def components(vs, es, edges):
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for e in es:
        a, b = edges[e]
        par[f(a)] = f(b)
    comp = {}
    for v in vs:
        comp.setdefault(f(v), set()).add(v)
    return list(comp.values())


def rank_rows(B, rows, cols):
    """rank of the submatrix B[rows, cols] over Q."""
    M = [[Fr(B[e][v]) for v in cols] for e in rows]
    r = 0
    ncol = len(cols)
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def ell(B, A, cols):
    """l(A) = |A| - rk B[A, cols]  (per-pattern relative cycle rank)."""
    return len(A) - rank_rows(B, list(A), cols)
