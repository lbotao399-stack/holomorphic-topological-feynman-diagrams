r"""Checks of Theorem thm:unified (UNIFIED.md section 2).  No htk import.

[A] exact two-route identity on random mixed graphs (bulk, defect and boundary vertices at once; sources lambda, mu,
    momenta kappa, current words), every (H,T) with H+T <= 6, T <= 2:
        formula_mixed == route1_mixed == route2_mixed   (every dt- and dX_f-coefficient, every U_a, every exponent);
    T >= 1: at least one boundary direction, one boundary vertex (fixed at u^a = 0, a in boundary), one defect vertex;
    T = 0: no real direction, fixed (defect) vertices and words only.
[N] negative controls (each must differ from route 1 on every eligible case): BC weight swapped, parity rule without
    (-1)^{out(v)}, plain sources, missing 2^{-k}, 2^{-k} over all directions, DEFECT unimodular normalization,
    reordering sign without sum_{a<a'} m_a |V^{a'}_b|, word with Jbar minus the X_f term, word with -Jbar.
[W] Gauss-Hermite quadrature of the word insertion (literal integral over C, no elimination) vs formula.
[P] proof ingredients of part (iii), exact over Q on random signed graphs:
    P1 Cauchy-Binet  U^s = prod t det A^s = sum_S det B^s_b[S]^2 prod_{e not in S} t_e;
    P2 greedy bound  U^s(s) >= prod_{e not in S_greedy} s_e,  |S_greedy cap A_k| = rk A_k;
    P3 duality  det C^s[:,S] != 0  =>  I \ S basis of the rows of B^s_b  (|S cap A| >= l^s(A) for all A);
    P4 hol currents (grounded, unsigned)  |Jbar_e| <= sum_v |lambda_v| (forest average), projector bound
       |(C^T M^{-1} C)_{ef}| <= (t_e t_f)^{-1/2}, energy  kappa^T A^{-1} kappa = sum_e t_e |wbar_e|^2.
usage: python3 check_unified.py [ntrials_per_pair] [nquad]
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mixed import (QI, I_UNIT, fdet, idet, signed_incidence, chi, chi_wrong, weight, assign_bits,  # noqa: E402
                   formula_mixed, formula_direction_w, route1_mixed, route2_mixed, nonzero, connected, rank_rows,
                   ell, total_degree, word_value)

PAIRS = [(H, T) for T in (0, 1, 2) for H in range(0, 7 - T) if H + T >= 1]


def rq(rng, lo=-4, hi=4, den=3):
    return Fr(rng.randint(lo, hi), rng.randint(1, den))


def rqi(rng):
    return QI(rq(rng), rq(rng))


def random_graph(rng, nvmin=3, nvmax=5, Nmax=6):
    while True:
        nv = rng.randint(nvmin, nvmax)
        N = rng.randint(nv - 1, min(Nmax, nv + 2))
        edges = []
        for _ in range(N):
            a, b = rng.sample(range(nv), 2)
            edges.append((a, b))
        if connected(nv, edges):
            return nv, edges


def random_mixed(rng, H, T, Nmax=6):
    """random graph, directions (random order), vertex roles:
    root  : fixed in every full-line direction (0 or random position), on the boundary (u=0) or integrated in boundary dirs;
    defect: fixed in a random nonempty subset of directions at random positions (u >= 0 in boundary directions);
    bndry : fixed at u^a = 0 in one boundary direction a, integrated in all other directions;
    bulk  : integrated in every direction (half-line in boundary directions)."""
    D = H + T
    kinds = ["real"] * T + ["hol"] * H
    rng.shuffle(kinds)
    reals = [a for a in range(D) if kinds[a] == "real"]
    bd = set()
    if T:
        bd = set(rng.sample(reals, 1 if (T == 1 or rng.random() < 0.6) else 2))
    nv, edges = random_graph(rng, 4 if T else 3, 5 if D <= 4 else 4, Nmax)
    N = len(edges)
    root = rng.randrange(nv)
    others = [v for v in range(nv) if v != root]
    rng.shuffle(others)
    roles = {}
    need = ["defect"] + (["bndry", "bulk"] if bd else [])
    for i, v in enumerate(others):
        roles[v] = need[i] if i < len(need) else rng.choice(["bulk", "bulk", "defect", "bndry" if bd else "defect"])
    fixed = [dict() for _ in range(D)]
    for a in range(D):
        if a not in bd:
            pos0 = rng.random() < 0.5
            if kinds[a] == "hol":
                z = QI(0) if pos0 else rqi(rng)
                fixed[a][root] = (z, QI(0) if pos0 else rqi(rng))
            else:
                fixed[a][root] = Fr(0) if pos0 else rq(rng)
        elif rng.random() < 0.5:
            fixed[a][root] = Fr(0)
    free_bd = sorted(a for a in bd if root not in fixed[a]) if len(bd) == 2 else []
    for v, r in roles.items():
        if r == "defect":
            sub = [a for a in range(D) if rng.random() < 0.5 and a not in free_bd[:1]] or [rng.randrange(D)]
            if len(sub) == D and D > 1:
                sub = sub[:-1]
            for a in sub:
                if kinds[a] == "hol":
                    fixed[a][v] = (rqi(rng), rqi(rng))
                else:
                    fixed[a][v] = Fr(rng.randint(0, 6), rng.randint(1, 3)) if a in bd else rq(rng)
        elif r == "bndry":
            cand = [a for a in sorted(bd) if a not in free_bd[:1]] or sorted(bd)
            a = rng.choice(cand)
            fixed[a][v] = Fr(0)
    dirs = []
    for a in range(D):
        I = [v for v in range(nv) if v not in fixed[a]]
        if kinds[a] == "hol":
            src = {v: rqi(rng) for v in I if rng.random() < 0.7}
            anti = {v: rqi(rng) for v in I if rng.random() < 0.4}
            dirs.append(dict(kind="hol", fixed=fixed[a], source=src, anti=anti))
        else:
            src = {v: rq(rng) for v in I if rng.random() < 0.7}
            d = dict(kind="real", fixed=fixed[a], source=src)
            if a in bd:
                mode = rng.choice(["N", "D", "mix"])
                d["eta"] = tuple(1 if mode == "N" else -1 if mode == "D" else rng.choice((1, -1)) for _ in range(N))
            dirs.append(d)
    words = {}
    for a in range(D):
        if kinds[a] == "hol" and rng.random() < 0.8:
            w = {}
            for _ in range(rng.randint(1, 3)):
                e = rng.randrange(N)
                w[e] = w.get(e, 0) + 1
            words[a] = w
    t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]
    return nv, edges, t, dirs, words, roles, bd


def describe(nv, edges, dirs, words, roles):
    kinds = "".join("b" if d.get("eta") is not None else ("r" if d["kind"] == "real" else "h") for d in dirs)
    rl = "".join(roles[v][0] for v in sorted(roles))
    wd = sum(sum(w.values()) for w in words.values())
    return "nv=%d N=%d dirs=%s roles=%s |word|=%d" % (nv, len(edges), kinds, rl, wd)


# ------------------------------------------------------------------ [A] + [N]
def chkA(ntr, rng, log):
    rows = []
    neg = {k: [0, 0] for k in ("bc_swap", "chi_wrong", "plain", "no_half", "k_all", "unimodular", "no_cross_sign",
                               "word_nofix", "word_neg")}
    feat = dict(corner=0, odd=0, nonuni=0, u0root=0, hfree=0, words=0, kappa=0, mu=0, defect_hol=0, Xf_nonzero=0)
    for (H, T) in PAIRS:
        t0 = time.time()
        ok1 = ok2 = n = terms = keys = trivial = resid_tot = 0
        while n < ntr:
            nv, E, t, dirs, words, roles, bd = random_mixed(rng, H, T)
            fo, fper, nonuni = formula_mixed(nv, E, t, dirs, words)
            if not nonzero(fo):
                trivial += 1
                if trivial % 5 == 0:   # zero draws: route 1 must vanish too (sampled)
                    r1, res, _ = route1_mixed(nv, E, t, dirs, words)
                    assert not nonzero(r1) and res == 0, "formula = 0, route 1 != 0"
                continue
            r1, resid, _ = route1_mixed(nv, E, t, dirs, words)
            r2, _ = route2_mixed(nv, E, t, dirs, words)
            a1, a2 = (r1 == fo and resid == 0), (r2 == fo)
            n += 1
            ok1 += a1
            ok2 += a2
            resid_tot += resid
            terms += sum(len(v) for v in fo.values())
            keys += len(fo)
            bdirs = [d for d in dirs if d.get("eta") is not None]
            feat["corner"] += len(bdirs) == 2
            feat["odd"] += any(chi(nv, E, d["eta"], v) > 0 for d in bdirs for v in range(nv) if v not in d["fixed"])
            feat["nonuni"] += nonuni > 0
            feat["u0root"] += any(any(x == 0 for x in d["fixed"].values()) for d in bdirs)
            feat["hfree"] += any(not d["fixed"] for d in bdirs)
            feat["words"] += bool(words)
            feat["kappa"] += any(d["kind"] == "real" and d["source"] for d in dirs)
            feat["mu"] += any(d.get("anti") for d in dirs)
            feat["defect_hol"] += any(d["kind"] == "hol" and len(d["fixed"]) >= 2 for d in dirs)
            feat["Xf_nonzero"] += any(any((x != 0 if not isinstance(x, tuple) else (x[0] or x[1])) for x in d["fixed"].values())
                                      for d in dirs)
            # negative controls
            first = next((a for a, d in enumerate(dirs) if d.get("eta") is not None), None)
            for var in ("bc_swap", "no_half", "k_all", "unimodular", "no_cross_sign", "word_nofix", "word_neg"):
                fv, fvper, _ = formula_mixed(nv, E, t, dirs, words, var)
                if var == "bc_swap":
                    elig = first is not None and fvper[first] != fper[first]
                elif var == "unimodular":
                    elig = nonuni > 0
                elif var == "no_half":
                    elig = any(d.get("eta") is not None and any(v not in d["fixed"] for v in range(nv)) for d in dirs)
                elif var == "k_all":
                    elig = first is not None and any(d.get("eta") is None and any(v not in d["fixed"] for v in range(nv))
                                                     for d in dirs)
                elif var == "no_cross_sign":
                    elig = fv != fo
                elif var == "word_nofix":
                    elig = fv != fo
                else:
                    elig = fv != fo
                if elig:
                    neg[var][1] += 1
                    neg[var][0] += fv != r1
            if bdirs:
                el = any(chi_wrong(nv, E, d["eta"], v) != chi(nv, E, d["eta"], v)
                         for d in bdirs for v in range(nv) if v not in d["fixed"])
                if el:
                    rw, resw, _ = route1_mixed(nv, E, t, dirs, words, chi_rule=chi_wrong)
                    neg["chi_wrong"][1] += 1
                    neg["chi_wrong"][0] += resw > 0 or rw != fo
                el = any(any(x != 0 for x in d["source"].values()) or
                         any(chi(nv, E, d["eta"], v) > 0 for v in range(nv) if v not in d["fixed"]) for d in bdirs)
                if el:
                    rp, resp, _ = route1_mixed(nv, E, t, dirs, words, source_mode="plain")
                    neg["plain"][1] += 1
                    neg["plain"][0] += resp > 0 or rp != fo
            print("   (%d,%d) %-60s r1=%s r2=%s keys=%d terms=%d nonuni=%d" %
                  (H, T, describe(nv, E, dirs, words, roles), a1, a2, len(fo), sum(len(v) for v in fo.values()), nonuni),
                  file=log, flush=True)
        rows.append((H, T, n, ok1, ok2, keys, terms, trivial, resid_tot, time.time() - t0))
    return rows, neg, feat


# ------------------------------------------------------------------ [W] quadrature of the word insertion
def chkW(nquad, nodes=90):
    """literal integrand over C: (top [dzbar_v] coefficient of wedge_e theta_e) * prod_e t_e^{-1} * word * e^{-sum|z_e|^2/t_e
    + lambda z + mu zbar}, tensor Gauss-Hermite in (x, y) with weight e^{-a(x^2+y^2)}, a = sum of 1/t_e at v (double)."""
    import numpy as np
    from halfspace import literal_top
    rng = random.Random(7)
    out = []
    cases = [
        (2, [(0, 1)], {0: (QI(0), QI(0))}, {1: QI(1, 1)}, {1: QI(Fr(1, 2), 0)}, {0: 2}),
        (2, [(1, 0), (0, 1)], {0: (QI(1, -1), QI(Fr(1, 2), 1))}, {1: QI(Fr(-1, 2), 1)}, {}, {0: 1, 1: 1}),
        (3, [(0, 1), (1, 2)], {0: (QI(0), QI(0)), 2: (QI(1), QI(2))}, {1: QI(1)}, {1: QI(0, 1)}, {1: 3}),
        (3, [(0, 1), (2, 1), (1, 0)], {0: (QI(1, 1), QI(0, 1)), 2: (QI(-1), QI(1, 1))}, {1: QI(0, 2)},
         {1: QI(1, -1)}, {0: 1, 1: 1, 2: 2}),
    ][:nquad]
    x, w = np.polynomial.hermite.hermgauss(nodes)

    def cf(q):
        q = QI.of(q)
        return complex(float(q.re), float(q.im))
    for nv, E, fx, lam, mu, word in cases:
        N = len(E)
        t = [Fr(rng.randint(1, 5), rng.randint(1, 3)) for _ in range(N)]
        d = dict(kind="hol", fixed=fx, source=lam, anti=mu)
        fo, per, _ = formula_mixed(nv, E, t, [d], {0: word})
        I = [v for v in range(nv) if v not in fx]
        v0 = I[0]
        fb = assign_bits(nv, N, [d])[0]
        B = signed_incidence(nv, E, [1] * N)
        top = literal_top(B, t, I, [f for f in range(nv) if f in fx], {f: fx[f][1] for f in fx}, fb, N)
        a = sum(float(Fr(1) / t[e]) for e, (p, q) in enumerate(E) if v0 in (p, q) and p != q)
        X, Y = np.meshgrid(x / np.sqrt(a), x / np.sqrt(a), indexing="ij")
        W = np.outer(w, w) / a
        Z = X + 1j * Y
        Zb = X - 1j * Y
        Xh = {v0: Z}
        Xb = {v0: Zb}
        for f in fx:
            Xh[f] = cf(fx[f][0])
            Xb[f] = cf(fx[f][1])
        expo = a * (X * X + Y * Y)
        wv = np.ones_like(Z)
        for e, (p, q) in enumerate(E):
            expo = expo - (Xh[p] - Xh[q]) * (Xb[p] - Xb[q]) / float(t[e])
            wv = wv / float(t[e])
        for e, pw in word.items():
            p, q = E[e]
            wv = wv * ((Xb[p] - Xb[q]) / float(t[e])) ** pw
        expo = expo + cf(lam.get(v0, 0)) * Z + cf(mu.get(v0, 0)) * Zb
        base = wv * np.exp(expo)
        res = {}
        for (mask, mono), c in top.items():
            val = np.sum(W * base * cf(c) * Zb ** mono[0]) / np.pi
            res[mask] = res.get(mask, 0) + val
        (Us, ex), form = next(iter(fo.items()))
        pref = np.exp(cf(ex)) / float(Us[0])
        vals = {m: pref * cf(c) for m, c in form.items()}
        scale = max(abs(v) for v in vals.values())
        diff = max(abs(res.get(m, 0) - vals.get(m, 0)) for m in set(res) | set(vals))
        out.append(diff / scale)
    return out


# ------------------------------------------------------------------ [P] proof ingredients of (iii)
def chkP(rng, ntr=120):
    st = dict(P1=[0, 0], P2=[0, 0], P3=[0, 0], P4a=[0, 0], P4b=[0, 0], P4c=[0, 0])
    for _ in range(ntr):
        nv, E = random_graph(rng, 2, 5, 7)
        N = len(E)
        F = set(rng.sample(range(nv), rng.randint(0, 2)))
        I = [v for v in range(nv) if v not in F]
        s = tuple(rng.choice((1, -1)) for _ in range(N))
        B = signed_incidence(nv, E, s)
        if rank_rows(B, list(range(N)), I) < len(I) or not I:
            continue
        t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]
        A = [[sum(Fr(B[e][v] * B[e][w]) / t[e] for e in range(N)) for w in I] for v in I]
        pt = Fr(1)
        for x in t:
            pt *= x
        U = pt * fdet(A).re
        cb = Fr(0)
        bases = []
        for S in combinations(range(N), len(I)):
            dd = idet([[B[e][v] for v in I] for e in S])
            if dd:
                bases.append(S)
                pr = Fr(1)
                for e in range(N):
                    if e not in S:
                        pr *= t[e]
                cb += dd * dd * pr
        st["P1"][1] += 1
        st["P1"][0] += cb == U
        # P2 greedy
        order = sorted(range(N), key=lambda e: t[e])
        Sg = []
        for e in order:
            if rank_rows(B, Sg + [e], I) > len(Sg):
                Sg.append(e)
        pr = Fr(1)
        for e in range(N):
            if e not in Sg:
                pr *= t[e]
        okk = all(len([e for e in Sg if e in order[:k]]) == rank_rows(B, order[:k], I) for k in range(1, N + 1))
        st["P2"][1] += 1
        st["P2"][0] += (U >= pr) and okk
        # P3 duality
        from check_boundary import left_kernel
        C = left_kernel(B, I, N)
        m = len(C)
        good = True
        for S in combinations(range(N), m):
            dc = fdet([[C[r][e] for e in S] for r in range(m)]).re if m else Fr(1)
            comp = tuple(e for e in range(N) if e not in S)
            isb = comp in [tuple(sorted(b)) for b in bases]
            if (dc != 0) != isb:
                good = False
            if dc != 0:
                for k in range(1, N + 1):
                    Ak = order[:k]
                    if len([e for e in S if e in Ak]) < ell(B, Ak, I):
                        good = False
        st["P3"][1] += 1
        st["P3"][0] += good
        # P4 (unsigned grounded, hol currents; projector; energy)
        if F:
            B0 = signed_incidence(nv, E, [1] * N)
            A0 = [[sum(Fr(B0[e][v] * B0[e][w]) / t[e] for e in range(N)) for w in I] for v in I]
            if fdet(A0).re != 0:
                lam = {v: rq(rng) for v in I}
                d = dict(kind="hol", fixed={f: (QI(0), QI(0)) for f in F}, source={v: QI(lam[v]) for v in I})
                out = formula_direction_w(nv, B0, t, d, {f: N + j for j, f in enumerate(sorted(F))})
                bound = sum(abs(x) for x in lam.values())
                st["P4a"][1] += 1
                st["P4a"][0] += all(abs(J.re) <= bound and J.im == 0 for J in out["Jbar"])
        d = dict(kind="real", fixed={f: Fr(0) for f in F}, source={v: rq(rng) for v in I})
        out = formula_direction_w(nv, B, t, d, {f: N + j for j, f in enumerate(sorted(F))})
        if out is None:
            continue
        Cn, Mm = out["C"], out["M"]
        m = len(Cn)
        if m:
            from check_defect import finv
            Mi = finv(Mm)
            K = [[sum((Cn[r][e] * Mi[r][q] * Cn[q][f] for r in range(m) for q in range(m)), QI(0)) for f in range(N)]
                 for e in range(N)]
            st["P4b"][1] += 1
            st["P4b"][0] += all(K[e][f].re * K[e][f].re * t[e] * t[f] <= 1 for e in range(N) for f in range(N))
        wb = [J / I_UNIT for J in out["Jbar"]]
        en = sum((Fr(t[e]) * (wb[e] * wb[e]).re for e in range(N)), Fr(0))
        st["P4c"][1] += 1
        st["P4c"][0] += (en == -out["expo"].re) and all(x.im == 0 for x in wb)
    return st


def main():
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    nquad = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    rng = random.Random(20261215)
    T0 = time.time()
    logname = os.path.join(HERE, "check_unified_cases.log")
    with open(logname, "w") as log:
        rows, neg, feat = chkA(ntr, rng, log)
    print("[A] exact identity formula == route 1 == route 2 (all dt, dX_f coefficients, U_a, exponents)")
    tot = [0, 0, 0]
    for (H, T, n, a1, a2, keys, terms, triv, res, sec) in rows:
        print("   (H,T)=(%d,%d): route1 %d/%d, route2 %d/%d, (U,Phi) keys %d, form terms %d, zero draws %d, "
              "non-cancelling erf/endpoint keys %d, %.1fs" % (H, T, a1, n, a2, n, keys, terms, triv, res, sec))
        tot[0] += n
        tot[1] += a1
        tot[2] += a2
    print("   total: route1 %d/%d, route2 %d/%d; features (graphs): %s" % (tot[1], tot[0], tot[2], tot[0], feat))
    print("[N] negative controls (fail = differs from route 1 / non-cancelling keys), eligible cases:")
    allneg = True
    for k, (a, b) in neg.items():
        print("   %-14s fails %d/%d" % (k, a, b))
        allneg &= (a == b and b > 0)
    t1 = time.time()
    w = chkW(nquad)
    print("[W] word insertion, Gauss-Hermite quadrature over C (literal integrand, 90x90 nodes, double) vs formula: max rel diff %s  %.1fs" %
          (", ".join("%.1e" % x for x in w), time.time() - t1))
    t2 = time.time()
    st = chkP(random.Random(99))
    print("[P] proof ingredients of (iii): " + ", ".join("%s %d/%d" % (k, a, b) for k, (a, b) in st.items()) +
          "  %.1fs" % (time.time() - t2))
    ok = (tot[1] == tot[0] and tot[2] == tot[0] and allneg and all(x < 1e-10 for x in w)
          and all(a == b for a, b in st.values()))
    print("check_unified %s; %.1fs" % ("PASS" if ok else "FAIL", time.time() - T0))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
