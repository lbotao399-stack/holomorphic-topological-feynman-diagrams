r"""Checks of Theorem thm:unifvanish (UNIFIED.md section 3).  No htk import.

[Atlas] every value of subject/atlas/db.json (bulk graphs, kappa = 0, bare and word): hypotheses evaluated on the
        canonical graph (one class F = {root}); every entry declared zero has value 0 (fixed sources: empty value;
        det_sum: polynomial = 0 at 3 seeded rational source points on the support).  Counts: declared zeros by
        hypothesis, zeros outside the hypotheses, nonzero entries outside the hypotheses (controls).
        Z3 on atlas graphs: S = I[U] (U a vertex set, S possibly disconnected), k = dim(span lambda cap Int(S)) + T.
[Rand]  random graphs with defect vertices (X_f = 0, dX_f = 0), current words, sources lambda, mu, momenta kappa, and
        boundary directions; targeted instances for each hypothesis Z0..Z5 (Z3a: k-free, Z3b: k >= 2 internal
        families, Z3c: boundary term sum_{a in bdry} l^sigma_a(S) needed); total degree <= N - 1; form at a rational t
        computed by route 2
        (mixed.route2_mixed: unfolded elimination, incidence minors, no C) and by the formula: declared => form == 0;
        controls (one hypothesis broken: kappa != 0, boundary direction, other fixed set, independent families,
        non-internal family, source off the series class, edge removed, doubled edge off V_f) outside all
        hypotheses => count nonzero.  vanish.hypotheses: Z3 over all S, min over all sign patterns for l^sigma_a,
        a in bdry (<= min over Sigma: declared here => declared by the theorem).
[Bdry]  boundary counterexamples: (Z2) and (Z5) with the real direction a boundary direction: exact nonzero form.
usage: python3 check_vanishing.py [ntarget] [atlas: 1|0]   (ntarget = 0: atlas only, cases log
       check_vanishing_atlas_cases.log; atlas = 0: targeted + boundary only, cases log check_vanishing_cases.log)
"""
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mixed import (QI, signed_incidence, formula_mixed, route2_mixed, nonzero, connected, rank_rows,  # noqa: E402
                   total_degree, chi)
from vanish import (hypotheses, declared, classes, family, series_classes, series_source, internal,  # noqa: E402
                    qrank, delta)

REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DB = os.path.join(REPO, "subject", "atlas", "db.json")


def dt_part(tot, N):
    """restriction dX_f = 0: keep the monomials in dt only."""
    out = {}
    for k, f in tot.items():
        g = {m: c for m, c in f.items() if m < (1 << N) and c}
        if g:
            out[k] = g
    return out


# ====================================================================== atlas
def tight_sets(nv, edges, D):
    N = len(edges)
    res = []
    for mask in range(1, 1 << nv):
        U = [v for v in range(nv) if mask >> v & 1]
        if len(U) < 2:
            continue
        S = [e for e, (a, b) in enumerate(edges) if (mask >> a & 1) and (mask >> b & 1)]
        if not S or len(S) == N:
            continue
        if (D - 1) * len(S) != D * len(U) - D - 1:
            continue
        touched = set()
        for e in S:
            touched |= set(edges[e])
        if touched != set(U) or not connected(nv, [edges[e] for e in S], U):
            continue
        res.append(mask)
    return res


def atlas_families(entry, nv):
    """list of (kind, vector over vertices) for the D families; kappa = 0."""
    H, T = entry["H"], entry["T"]
    fams = []
    if entry["kind"] == "fixed":
        rows = entry["sources"]
        for a in range(H):
            fams.append(("hol", [Fr(rows[v][a]) for v in range(nv)]))
    for _ in range(T):
        fams.append(("real", [Fr(0)] * nv))
    return fams


def atlas_series_vec(vec, edges, Q, nv):
    root = nv - 1
    d = {v: QI(vec[v]) for v in range(nv) if v != root}
    d["r"] = QI(vec[root])
    return series_source(d, edges, Q, frozenset([root]), nv)


def eval_det_sum(entry, nv, H, rng):
    """value of a det_sum entry at random rational sources on the support (last = -sum); dict label -> Fr."""
    sup = entry["sources"]["support"]
    lam = {v: [Fr(0)] * H for v in range(nv)}
    for v in sup[:-1]:
        lam[v] = [Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(H)]
    lam[sup[-1]] = [-sum(lam[v][i] for v in sup[:-1]) for i in range(H)]
    tot = {}
    for term in entry["value"]:
        prod = Fr(1)
        for fac in term["factors"]:
            cols = []
            for col in fac:
                vec = []
                for blk in col:
                    s = [Fr(0)] * H
                    for v, c in blk.items():
                        for i in range(H):
                            s[i] += Fr(c) * lam[int(v)][i]
                    vec.extend(s)
                cols.append(vec)
            m = len(cols)
            Mx = [[cols[j][i] for j in range(m)] for i in range(m)]
            prod *= fdet_fr(Mx)
        for lab, q in term["coeff"].items():
            tot[lab] = tot.get(lab, Fr(0)) + Fr(q) * prod
    return {k: v for k, v in tot.items() if v}, lam


def fdet_fr(M):
    M = [list(r) for r in M]
    n = len(M)
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def frsolve(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def atlas_form_nonzero(nv, edges, lams, T, t):
    """bulk form at a rational t (root nv-1 fixed at 0).  T = 0: coefficient of dt_{I minus last edge} of
    prod_{a,r} psi^a_r = det[C_re Jbar^a_e] (exact); T = 1: mixed.formula_mixed with kappa = 0."""
    N = len(edges)
    root = nv - 1
    if T == 1:
        dirs = [dict(kind="hol", fixed={root: (QI(0), QI(0))}, source={v: QI(l[v]) for v in range(nv) if v != root and l[v]})
                for l in lams] + [dict(kind="real", fixed={root: Fr(0)}, source={})]
        return nonzero(formula_mixed(nv, edges, t, dirs)[0])
    from check_boundary import left_kernel
    B = signed_incidence(nv, edges, [1] * N)
    I = [v for v in range(nv) if v != root]
    Bb = [[Fr(B[e][v]) for v in I] for e in range(N)]
    A = [[sum(Bb[e][i] * Bb[e][j] / t[e] for e in range(N)) for j in range(len(I))] for i in range(len(I))]
    C = left_kernel(Bb, list(range(len(I))), N)
    rows = []
    for l in lams:
        x = frsolve(A, [Fr(l[v]) for v in I])
        J = [sum(Bb[e][i] * x[i] for i in range(len(I))) / t[e] for e in range(N)]
        for c in C:
            rows.append([Fr(c[e]) * J[e] for e in range(N - 1)])
    assert len(rows) == N - 1
    return fdet_fr(rows) != 0


def s_candidates(nv, edges, n, D):
    """S = I[U] (U vertex set; S possibly disconnected) with deficiency |S| - D l(S) <= Delta(D, n - l(S)), l(S) < n."""
    import numpy as np
    masks = np.arange(1 << nv, dtype=np.int64)
    em = [(1 << a) | (1 << b) for a, b in edges]
    size = np.zeros(1 << nv, dtype=np.int64)
    touch = np.zeros(1 << nv, dtype=np.int64)
    for m_ in em:
        ins = (masks & m_) == m_
        size += ins
        touch |= np.where(ins, m_, 0)
    pc = np.array([bin(x).count("1") for x in range(1 << nv)], dtype=np.int64)
    nt = pc[touch]
    # c(S) <= |touched|/2  =>  l(S) <= |S| - |touched|/2;  necessary: |S| - D l(S) <= Delta(D, .) <= C(D, 2)
    keep = (size > 0) & (size - D * (size - nt + nt // 2) <= D * (D - 1) // 2)
    out = []
    for mask in np.nonzero(keep)[0].tolist():
        S = [e for e, (a, b) in enumerate(edges) if (mask >> a & 1) and (mask >> b & 1)]
        par = {}

        def f(x):
            par.setdefault(x, x)
            while par[x] != x:
                x = par[x]
            return x
        for e in S:
            a, b = edges[e]
            par[f(a)] = f(b)
        comps = {}
        for x in list(par):
            comps.setdefault(f(x), set()).add(x)
        comps = list(comps.values())
        touched = set(par)
        ell = len(S) - len(touched) + len(comps)
        if ell >= n or len(S) - D * ell > delta(D, n - ell):
            continue
        out.append((len(S), ell, touched, comps))
    if not out:
        return dict(list=[], size=np.zeros(0), ell=np.zeros(0), K=np.zeros((0, 1, nv), dtype=np.float32))
    R = max(nv - len(c[2]) + len(c[3]) for c in out)
    K = np.zeros((len(out), R, nv), dtype=np.float32)
    for i, (size_, ell_, touched, comps) in enumerate(out):
        r = 0
        for v in range(nv):
            if v not in touched:
                K[i, r, v] = 1.0
                r += 1
        for c in comps:
            for u in c:
                K[i, r, u] = 1.0
            r += 1
    return dict(list=out, size=np.array([c[0] for c in out]), ell=np.array([c[1] for c in out]), K=K)


Z3_SAMPLE = 0.3


def atlas_hyp(nv, edges, n, D, H, T, lams, cg, do_z3=True):
    """hypotheses of Theorem thm:unifvanish for a bulk atlas entry (one class F = {root}, kappa = 0)."""
    why = []
    if T >= 1 and n % 2 == 1:
        why.append("Z1")
    if T >= 2 and n >= 1:
        why.append("Z2")
    rk_full = qrank([[l[v] for l in lams] for v in range(nv)], H) if H else 0
    if H >= 1 and n >= 1 and rk_full < H:
        why.append("Z4")
    import numpy as np
    if do_z3 and not why:
        if "cand" not in cg:
            cg["cand"] = s_candidates(nv, edges, n, D)
        cand = cg["cand"]
        if len(cand["list"]):
            if H:
                Lf = np.array([[float(l[v]) for l in lams] for v in range(nv)], dtype=np.float64)
                kh = np.empty(len(cand["list"]), dtype=np.int64)
                for c0 in range(0, len(kh), 20000):
                    P = cand["K"][c0:c0 + 20000].astype(np.float64) @ Lf
                    kh[c0:c0 + 20000] = rk_full - np.linalg.matrix_rank(P, tol=1e-9)
            else:
                kh = np.zeros(len(cand["list"]), dtype=np.int64)
            kk = kh + T
            m = n - cand["ell"]
            c2 = lambda x: np.where(x > 1, x * (x - 1) // 2, 0)
            dl = c2(kk) - c2(np.maximum(kk - m, 0))
            hit = np.nonzero(D * cand["ell"] + dl >= cand["size"])[0]
            for i in hit.tolist():
                size, ell, touched, comps = cand["list"][i]
                cons = [[l[v] for l in lams] for v in range(nv) if v not in touched]
                cons += [[sum(l[v] for v in c) for l in lams] for c in comps]
                k = (rk_full - qrank(cons, H) if H else 0) + T  # exact confirmation
                if D * ell + delta(k, n - ell) >= size:
                    why.append("Z3")
                    break
    if T == 1 and H >= 1 and n >= 2 and n % 2 == 0:
        for Q in cg["series"]:
            if any(atlas_series_vec(l, edges, Q, nv) for l in lams):
                why.append("Z5")
                break
    return why


def atlas_check(log):
    t0 = time.time()
    db = json.load(open(DB))
    graphs = {g["id"]: g for g in db["graphs"]}
    rng = random.Random(20261214)
    cache = {}
    st = dict(entries=0, declared=0, declared_zero=0, by={}, zero_total=0, zero_outside=0, nonzero_outside=0,
              det_sum_declared=0, bad=[], zero_outside_by={}, z3_scanned=0, z3_scanned_nonzero=0)
    zsample = random.Random(20261215)
    for entry in sorted(db["values"], key=lambda x: (x["id"], x["uid"])):
        g = graphs[entry["id"]]
        nv, edges, n, D = g["nv"], [tuple(e) for e in g["edges"]], g["n"], g["D"]
        H, T = entry["H"], entry["T"]
        st["entries"] += 1
        key = entry["id"]
        if key not in cache:
            cache.clear()
            cache[key] = dict(series=series_classes(edges, frozenset([nv - 1]), nv))
        cg = cache[key]
        if entry["kind"] == "fixed":
            lams = [[Fr(entry["sources"][v][a]) for v in range(nv)] for a in range(H)]
        else:
            sample = eval_det_sum(entry, nv, H, rng)
            lamd = sample[1]
            lams = [[lamd[v][a] for v in range(nv)] for a in range(H)]
        isz = (entry["kind"] == "fixed" and not entry["value"])
        if entry["kind"] == "det_sum":
            vals = [sample[0]] + [eval_det_sum(entry, nv, H, rng)[0] for _ in range(2)]
            isz = all(not v for v in vals)
        do_z3 = isz or zsample.random() < Z3_SAMPLE
        st["z3_scanned"] += do_z3
        st["z3_scanned_nonzero"] += do_z3 and not isz
        why = atlas_hyp(nv, edges, n, D, H, T, lams, cg, do_z3)
        st["zero_total"] += isz
        if why:
            st["declared"] += 1
            st["declared_zero"] += isz
            st["det_sum_declared"] += entry["kind"] == "det_sum"
            for w in why:
                st["by"][w] = st["by"].get(w, 0) + 1
            if not isz:
                st["bad"].append((entry["uid"], why))
        else:
            if isz:
                st["zero_outside"] += 1
                tq = [Fr(k + 2, k + 1) for k in range(len(edges))]
                fnz = atlas_form_nonzero(nv, edges, lams, T, tq)
                st["zero_outside_form_nonzero"] = st.get("zero_outside_form_nonzero", 0) + fnz
                k = (H, T, "word" if entry["word"] else "bare")
                st["zero_outside_by"][str(k)] = st["zero_outside_by"].get(str(k), 0) + 1
                print("   zero outside hypotheses: %s %s H=%d T=%d n=%d word=%s; form at t_k=(k+2)/(k+1) nonzero: %s" %
                      (entry["uid"], entry["id"], H, T, n, entry["word"], fnz), file=log)
            else:
                st["nonzero_outside"] += 1
    st["seconds"] = time.time() - t0
    return st


# ====================================================================== random targeted instances
def rq(rng, lo=-4, hi=4, den=3, nz=False):
    while True:
        x = Fr(rng.randint(lo, hi), rng.randint(1, den))
        if x or not nz:
            return x


def rqi(rng, nz=False):
    while True:
        z = QI(rq(rng), rq(rng))
        if z or not nz:
            return z


def rgraph(rng, nvmin=3, nvmax=6, extra=(1, 3), simple=True):
    while True:
        nv = rng.randint(nvmin, nvmax)
        N = nv - 1 + rng.randint(*extra)
        edges = []
        tries = 0
        while len(edges) < N and tries < 200:
            tries += 1
            a, b = rng.sample(range(nv), 2)
            if simple and ((a, b) in edges or (b, a) in edges):
                continue
            edges.append((a, b))
        if len(edges) == N and connected(nv, edges):
            return nv, edges


def mkdir_(kind, F, I, rng, src="rand", eta=None, N=0):
    if kind == "hol":
        fixed = {v: (QI(0), QI(0)) for v in F}
        s = {v: rqi(rng, nz=True) for v in I if rng.random() < 0.9} if src == "rand" else {}
        anti = {v: rqi(rng) for v in I if rng.random() < 0.3}
        return dict(kind="hol", fixed=fixed, source=s, anti=anti)
    fixed = {v: Fr(0) for v in F}
    s = {v: rq(rng, nz=True) for v in I if rng.random() < 0.9} if src == "rand" else {}
    d = dict(kind="real", fixed=fixed, source=s)
    if eta is not None:
        d["eta"] = eta
    return d


def rwords(rng, dirs, N):
    w = {}
    for a, d in enumerate(dirs):
        if d["kind"] == "hol" and rng.random() < 0.7:
            ww = {}
            for _ in range(rng.randint(1, 2)):
                e = rng.randrange(N)
                ww[e] = ww.get(e, 0) + 1
            w[a] = ww
    return w


def nonadjacent(nv, edges, F):
    adj = set()
    for p, q in edges:
        if p in F:
            adj.add(q)
        if q in F:
            adj.add(p)
    return [v for v in range(nv) if v not in F and v not in adj]


def base_case(rng, H, T, nvmin=3, nvmax=6, extra=(1, 3)):
    """generic instance: root nv-1 fixed (0) in every direction; fixed sets {root} or {root, x} (x not adjacent
    to root: no edge inside a fixed set); generic nonzero sources and momenta."""
    for _ in range(200):
        nv, edges = rgraph(rng, nvmin, nvmax, extra)
        root = nv - 1
        pool = [frozenset([root])]
        na = nonadjacent(nv, edges, {root})
        if na:
            pool.append(frozenset([root, rng.choice(na)]))
        kinds = ["real"] * T + ["hol"] * H
        rng.shuffle(kinds)
        dirs = []
        for k in kinds:
            F = pool[0] if (len(pool) == 1 or rng.random() < 0.6) else pool[1]
            dirs.append(mkdir_(k, F, [v for v in range(nv) if v not in F], rng))
        if total_degree(nv, len(edges), dirs) <= len(edges) - 1:
            return nv, edges, dirs
    return None


def nondeg_eta(nv, edges, d, rng):
    """random eta with every V_b-V_f edge non-degenerate: eta_e = (-1)^{[e(1) in V_b]} (p_e != 0 at X_f = 0)."""
    return [(-1 if q not in d["fixed"] else 1) if ((p in d["fixed"]) != (q in d["fixed"])) else rng.choice((1, -1))
            for p, q in edges]


def even_eta(nv, edges, d, rng):
    """eta (per edge) with chi^a_v = -1 at every integrated vertex v (tree solve over GF(2), root side free)."""
    N = len(edges)
    I = [v for v in range(nv) if v not in d["fixed"]]
    for _ in range(200):
        eta = [rng.choice((1, -1)) for _ in range(N)]
        # spanning forest rooted at the fixed vertices: fix eta on tree edges leaf-up
        F = [v for v in range(nv) if v in d["fixed"]]
        if not F:
            return None
        par, order, seen = {}, [], set(F)
        frontier = list(F)
        while frontier:
            x = frontier.pop()
            for e, (p, q) in enumerate(edges):
                y = q if p == x else p if q == x else None
                if y is not None and y not in seen:
                    seen.add(y)
                    par[y] = e
                    order.append(y)
                    frontier.append(y)
        if len(seen) < nv:
            return None
        for v in reversed(order):
            e = par[v]
            c = chi(nv, edges, eta, v)
            if c > 0:
                eta[e] = -eta[e]
        if all(chi(nv, edges, eta, v) < 0 for v in I):
            return tuple(eta)
    return None


def target(rng, z):
    """instance with hypothesis z built in, and a control (one condition broken)."""
    for _ in range(400):
        mode = None
        if z == "Z0":
            H, T = rng.choice([(1, 1), (2, 1), (0, 2), (2, 0), (1, 2), (1, 0), (0, 1)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            sub = rng.choice(["edge in V_f", "wall edge", "odd vertex"]) if T else "edge in V_f"
            if sub == "edge in V_f":
                a = rng.randrange(len(dirs))
                d = dirs[a]
                root = nv - 1
                es = [e for e, (p, q) in enumerate(edges) if root in (p, q)]
                e = rng.choice(es)
                p, q = edges[e]
                x = q if p == root else p
                ctrl = json_copy(dirs)
                zero = (QI(0), QI(0)) if d["kind"] == "hol" else Fr(0)
                d["fixed"][x] = zero
                d["source"].pop(x, None)
                if d.get("anti"):
                    d["anti"].pop(x, None)
            else:
                a = next(i for i, d in enumerate(dirs) if d["kind"] == "real")
                d = dirs[a]
                eta = nondeg_eta(nv, edges, d, rng)
                I = [v for v in range(nv) if v not in d["fixed"]]
                d["source"] = {v: rq(rng, nz=True) for v in I}
                d["eta"] = tuple(eta)
                ctrl = json_copy(dirs)
                if sub == "wall edge":
                    wall = [e for e, (p, q) in enumerate(edges) if (p in d["fixed"]) != (q in d["fixed"])]
                    e = rng.choice(wall)
                    eta[e] = -eta[e]
                    d["eta"] = tuple(eta)
                else:
                    odd = [v for v in I if chi(nv, edges, eta, v) > 0]
                    if not odd:
                        continue
                    del d["source"][rng.choice(odd)]
            mode = sub
        elif z == "Z1":
            H, T = rng.choice([(1, 1), (2, 1), (0, 1), (1, 2), (3, 1)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            a = next(i for i, d in enumerate(dirs) if d["kind"] == "real")
            d = dirs[a]
            m = len(edges) - sum(1 for v in range(nv) if v not in d["fixed"])
            if m % 2 == 0:
                na = nonadjacent(nv, edges, set(d["fixed"]))
                if not na:
                    continue
                v = rng.choice(na)
                d["fixed"][v] = Fr(0)
                d["source"].pop(v, None)
            if total_degree(nv, len(edges), dirs) > len(edges) - 1:
                continue
            if rng.random() < 0.4:
                eta = even_eta(nv, edges, d, rng)
                if eta is None:
                    continue
                d["eta"] = eta
            ctrl = json_copy(dirs)
            d["source"] = {}
            mode = "kappa^a != 0"
        elif z == "Z2":
            H, T = rng.choice([(0, 2), (1, 2), (2, 2), (0, 3)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            reals = [i for i, d in enumerate(dirs) if d["kind"] == "real"]
            a, b = rng.sample(reals, 2)
            dirs[b]["fixed"] = dict(dirs[a]["fixed"])
            dirs[a]["source"] = {}
            dirs[b]["source"] = {}
            if total_degree(nv, len(edges), dirs) > len(edges) - 1:
                continue
            ctrl = json_copy(dirs)
            mode = rng.choice(["kappa", "F"])
            I = [v for v in range(nv) if v not in dirs[a]["fixed"]]
            if mode == "kappa":
                ctrl[a]["source"] = {v: rq(rng, nz=True) for v in I}
            elif mode == "bdry":
                eta = even_eta(nv, edges, ctrl[a], rng)
                if eta is None:
                    continue
                ctrl[a]["eta"] = eta
            else:
                F2 = dict(ctrl[b]["fixed"])
                na = nonadjacent(nv, edges, set(F2))
                if not na:
                    continue
                F2[rng.choice(na)] = Fr(0)
                ctrl[b]["fixed"] = F2
        elif z == "Z3a":
            H, T = rng.choice([(1, 1), (2, 0), (0, 2), (1, 2), (2, 1)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            F = dict(dirs[0]["fixed"])
            for d in dirs:
                d["fixed"] = {v: (QI(0), QI(0)) if d["kind"] == "hol" else Fr(0) for v in F}
                d["source"] = {v: x for v, x in d["source"].items() if v not in F}
            ctrl = json_copy(dirs)
            e = rng.randrange(len(edges))
            edges = edges + [edges[e]]
            mode = "edge removed"
        elif z == "Z3c":
            # boundary term of (Z3): doubled edge (root, x); one class direction (l_F = 1) + boundary directions with
            # root in V^a_f (l^sigma_a = 1 for every sigma); control: doubled edge (x, y) off every V^a_f (l^sigma_a >= 0)
            H, T = rng.choice([(1, 1), (0, 2), (1, 2), (0, 3)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            root = nv - 1
            reals = [i for i, d in enumerate(dirs) if d["kind"] == "real"]
            bdry = reals if H == 1 else reals[1:]
            allF = set().union(*[set(d["fixed"]) for d in dirs])
            es = [e for e, (p, q) in enumerate(edges) if root in (p, q)]
            eo = [e for e, (p, q) in enumerate(edges) if p not in allF and q not in allF]
            if not es or not eo:
                continue
            edges0 = edges
            edges = edges0 + [edges0[rng.choice(es)]]
            cedges_c = edges0 + [edges0[rng.choice(eo)]]
            ctrl = json_copy(dirs)
            for a in bdry:
                src = {v: rq(rng, nz=True) for v in range(nv) if v not in dirs[a]["fixed"]}
                for E_, D_ in ((edges, dirs), (cedges_c, ctrl)):
                    D_[a]["source"] = dict(src)
                    D_[a]["eta"] = tuple(nondeg_eta(nv, E_, D_[a], rng))
            mode = "doubled edge off V_f"
        elif z == "Z4":
            H, T = rng.choice([(2, 0), (2, 1), (3, 0), (3, 1), (2, 2)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            hols = [i for i, d in enumerate(dirs) if d["kind"] == "hol"]
            a, b = rng.sample(hols, 2)
            dirs[b]["fixed"] = dict(dirs[a]["fixed"])
            if total_degree(nv, len(edges), dirs) > len(edges) - 1:
                continue
            ctrl = json_copy(dirs)
            c = rqi(rng) if rng.random() < 0.8 else QI(0)
            dirs[b]["source"] = {v: c * x for v, x in dirs[a]["source"].items()}
            mode = "independent families"
        elif z == "Z3b":
            H, T = rng.choice([(2, 0), (1, 1), (0, 2), (2, 1), (1, 2), (3, 0), (3, 1), (4, 0)])
            bc = base_case(rng, H, T)
            if bc is None:
                continue
            nv, edges, dirs = bc
            F = dict(dirs[0]["fixed"])
            for d in dirs:
                d["fixed"] = {v: (QI(0), QI(0)) if d["kind"] == "hol" else Fr(0) for v in F}
                d["source"] = {v: x for v, x in d["source"].items() if v not in F}
            D = len(dirs)
            nF = len(edges) - (nv - len(F))
            kk = rng.randint(2, min(D, 4))
            cyc = find_cycle(nv, edges, set(F), D + delta(kk, nF - 1))
            if cyc is None or nF < 2:
                continue
            S, VS = cyc
            pick = rng.sample(range(D), kk)
            for i in pick:
                d = dirs[i]
                vals = {}
                inner = [v for v in VS if v != "r"]
                for v in inner:
                    vals[v] = rqi(rng, nz=True) if d["kind"] == "hol" else rq(rng, nz=True)
                if "r" not in VS:
                    sm = sum((QI.of(x) for x in vals.values()), QI(0))
                    vals[inner[0]] = vals[inner[0]] - (sm if d["kind"] == "hol" else sm.re)
                d["source"] = {v: x for v, x in vals.items() if QI.of(x) != 0}
            ctrl = json_copy(dirs)
            i = pick[-1]
            off = [v for v in range(nv) if v not in F and v not in VS]
            if not off:
                continue
            v = rng.choice(off)
            ctrl[i]["source"][v] = rqi(rng, nz=True) if ctrl[i]["kind"] == "hol" else rq(rng, nz=True)
            mode = "family off S"
        elif z == "Z5":
            H = rng.choice([1, 2])
            nv, edges = rgraph(rng, 3, 5, (1, 3))
            e = rng.randrange(len(edges))
            p, q = edges[e]
            w = nv
            nv += 1
            edges = edges[:e] + [(p, w), (w, q)] + edges[e + 1:]
            root = nv - 2
            F = {root}
            N = len(edges)
            nF = N - (nv - 1)
            if nF % 2 or nF < 2:
                continue
            dirs = [mkdir_("real", F, [], rng, src="none")]
            for _ in range(H):
                dirs.append(mkdir_("hol", F, [v for v in range(nv) if v not in F], rng))
            rng.shuffle(dirs)
            if total_degree(nv, N, dirs) > N - 1:
                continue
            Qs = series_classes(edges, frozenset(F), nv)
            if not Qs:
                continue
            Q = rng.choice(Qs)
            j = {e2: rqi(rng, nz=True) for e2 in Q}
            B = signed_incidence(nv, edges, [1] * N)
            hol = next(i for i, d in enumerate(dirs) if d["kind"] == "hol")
            real = next(i for i, d in enumerate(dirs) if d["kind"] == "real")
            ctrl = json_copy(dirs)
            lam = {}
            for v in range(nv):
                if v in F:
                    continue
                sm = sum((j[e2] * B[e2][v] for e2 in Q), QI(0))
                if sm:
                    lam[v] = sm
            dirs[hol]["source"] = lam
            mode = rng.choice(["kappa", "off"])
            if mode != "off":
                ctrl[hol]["source"] = dict(lam)
            if mode == "kappa":
                ctrl[real]["source"] = {v: rq(rng, nz=True) for v in range(nv) if v not in F}
            elif mode == "bdry":
                eta = even_eta(nv, edges, ctrl[real], rng)
                if eta is None:
                    continue
                ctrl[real]["eta"] = eta
        N = len(edges)
        if total_degree(nv, N, dirs) > N - 1:
            continue
        cedges = edges[:-1] if z == "Z3a" else cedges_c if z == "Z3c" else edges
        if total_degree(nv, len(cedges), ctrl) > len(cedges) - 1:
            ctrl = None
        return nv, edges, dirs, ctrl, cedges, mode
    return None


def find_cycle(nv, edges, F, Lmax):
    """a cycle of Gamma_F (F -> 'r') with at most Lmax edges: (edge list, vertex set)."""
    def m(x):
        return "r" if x in F else x
    adj = {}
    for e, (a, b) in enumerate(edges):
        a, b = m(a), m(b)
        if a == b:
            continue
        adj.setdefault(a, []).append((b, e))
        adj.setdefault(b, []).append((a, e))
    best = None
    for s in adj:
        # BFS shortest cycle through s
        from collections import deque
        par = {s: (None, None)}
        dist = {s: 0}
        dq = deque([s])
        while dq:
            x = dq.popleft()
            for y, e in adj[x]:
                if e == par[x][1]:
                    continue
                if y not in dist:
                    dist[y] = dist[x] + 1
                    par[y] = (x, e)
                    dq.append(y)
                else:
                    # cycle x..s..y + e
                    px, py = [], []
                    u = x
                    while u is not None:
                        px.append(u)
                        u = par[u][0]
                    u = y
                    while u is not None:
                        py.append(u)
                        u = par[u][0]
                    common = next(c for c in px if c in py)
                    es = [e]
                    u = x
                    while u != common:
                        es.append(par[u][1])
                        u = par[u][0]
                    u = y
                    while u != common:
                        es.append(par[u][1])
                        u = par[u][0]
                    if len(set(es)) == len(es) and (best is None or len(es) < len(best[0])):
                        vs = set()
                        for ee in es:
                            vs |= {m(edges[ee][0]), m(edges[ee][1])}
                        best = (es, vs)
    if best is None or len(best[0]) > Lmax:
        return None
    return best


def json_copy(dirs):
    out = []
    for d in dirs:
        c = dict(d)
        c["fixed"] = dict(d["fixed"])
        c["source"] = dict(d["source"])
        if d.get("anti") is not None:
            c["anti"] = dict(d["anti"])
        out.append(c)
    return out


def rand_t(rng, N):
    return [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]


def random_check(ntarget, log):
    rng = random.Random(20261216)
    st = {}
    for z in ("Z0", "Z1", "Z2", "Z3a", "Z3b", "Z3c", "Z4", "Z5"):
        s = dict(declared=0, zero=0, formula_eq=0, ctrl=0, ctrl_nonzero=0, ctrl_declared=0, kappa=0, words=0,
                 bdry=0, defects=0, other_hyp=0, seconds=0.0)
        t0 = time.time()
        made = 0
        while made < ntarget:
            out = target(rng, z)
            if out is None:
                continue
            nv, edges, dirs, ctrl, cedges, mode = out
            N = len(edges)
            h = hypotheses(nv, edges, dirs)
            if h[z[:2]] is None:
                continue
            made += 1
            words = rwords(rng, dirs, N)
            t = rand_t(rng, N)
            r2 = dt_part(route2_mixed(nv, edges, t, dirs, words)[0], N)
            fo = dt_part(formula_mixed(nv, edges, t, dirs, words)[0], N)
            s["declared"] += 1
            s["zero"] += not nonzero(r2)
            s["formula_eq"] += r2 == fo
            s["kappa"] += any(d["kind"] == "real" and d["source"] for d in dirs)
            s["words"] += bool(words)
            s["bdry"] += any(d.get("eta") is not None for d in dirs)
            s["defects"] += any(len(d["fixed"]) >= 2 for d in dirs)
            s["other_hyp"] += len(declared(h)) > 1
            print("   %s declared %s zero=%s nv=%d N=%d dirs=%s" %
                  (z, declared(h), not nonzero(r2), nv, N,
                   "".join("b" if d.get("eta") is not None else d["kind"][0] for d in dirs)), file=log, flush=True)
            if ctrl is not None:
                hc = hypotheses(nv, cedges, ctrl)
                if declared(hc):
                    s["ctrl_declared"] += 1
                else:
                    tc = rand_t(rng, len(cedges))
                    wc = rwords(rng, ctrl, len(cedges))
                    rc = dt_part(route2_mixed(nv, cedges, tc, ctrl, wc)[0], len(cedges))
                    fc = dt_part(formula_mixed(nv, cedges, tc, ctrl, wc)[0], len(cedges))
                    s["ctrl"] += 1
                    s["ctrl_nonzero"] += nonzero(rc)
                    s["formula_eq"] += 0
                    assert rc == fc, "control: route 2 != formula"
                    s.setdefault("ctrl_modes", {})
                    s["ctrl_modes"].setdefault(mode, [0, 0])
                    s["ctrl_modes"][mode][0] += nonzero(rc)
                    s["ctrl_modes"][mode][1] += 1
                    print("   %s control (%s) nonzero=%s" % (z, mode, nonzero(rc)), file=log, flush=True)
                    if not nonzero(rc):
                        print("      zero control: nv=%d edges=%s dirs=%s" % (nv, cedges, [(d["kind"], sorted(d["fixed"]),
                              {v: str(x) for v, x in d["source"].items()}, d.get("eta")) for d in ctrl]), file=log, flush=True)
        s["seconds"] = time.time() - t0
        st[z] = s
    return st


# ====================================================================== boundary counterexamples
def bdry_counterexamples():
    """theta graph on 0,1,2,3 (cycles 0-1-2, 0-3-2) with root 4 attached to 1; t = (1,2,3,4,5,6), kappa = 0;
    orientation: first in lexicographic order with chi_v = -1 at 0,1,2,3 for eta = bc (all edges).
    Z2-fail: (H,T) = (0,2), direction 0 boundary, direction 1 full line, same F = {4}.
    Z5-fail: (H,T) = (1,1), direction 0 boundary, direction 1 hol, lambda = B^T chi_{e} (dipole on (0,3), series class
    {(0,3),(3,2)})."""
    import mpmath as mp
    from itertools import product
    from mixed import route1_mixed
    mp.mp.dps = 40
    nv = 5
    base = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 2), (1, 4)]
    t = [Fr(k) for k in range(1, 7)]
    F = {4: Fr(0)}
    res = []
    for name, H in (("Z2", 0), ("Z5", 1)):
        for bc in (-1, 1):
            for orient in product((0, 1), repeat=len(base)):
                edges = [(q, p) if o else (p, q) for (p, q), o in zip(base, orient)]
                if all(chi(nv, edges, tuple([bc] * len(base)), v) < 0 for v in range(4)):
                    break
            N = len(edges)
            B = signed_incidence(nv, edges, [1] * N)
            if H == 1:
                Q = next(Q for Q in series_classes(edges, frozenset([4]), nv) if 3 in Q)
            N = len(edges)
            d0 = dict(kind="real", fixed=dict(F), source={}, eta=tuple([bc] * N))
            if H == 0:
                d1 = dict(kind="real", fixed=dict(F), source={})
            else:
                d1 = dict(kind="hol", fixed={4: (QI(0), QI(0))}, source={v: QI(B[3][v]) for v in range(4) if B[3][v]})
            dirs = [d0, d1]
            bulk = [dict(d0), d1]
            del bulk[0]["eta"]
            fb = dt_part(formula_mixed(nv, edges, t, bulk)[0], N)
            r2b = dt_part(route2_mixed(nv, edges, t, bulk)[0], N)
            fo = dt_part(formula_mixed(nv, edges, t, dirs)[0], N)
            r2 = dt_part(route2_mixed(nv, edges, t, dirs)[0], N)
            r1t, resid, _ = route1_mixed(nv, edges, t, dirs)
            r1 = dt_part(r1t, N)
            vals = {}
            for (Us, ex), form in fo.items():
                pref = mp.mpf(1)
                for U, d in zip(Us, dirs):
                    w = mp.mpf(1) if d["kind"] == "hol" else mp.mpf(1) / 2
                    pref *= (mp.mpf(U.numerator) / U.denominator) ** (-w)
                for m, c in form.items():
                    cv = mp.mpc(mp.mpf(c.re.numerator) / c.re.denominator, mp.mpf(c.im.numerator) / c.im.denominator)
                    vals[m] = vals.get(m, 0) + pref * cv
            mx = max(vals.items(), key=lambda kv: abs(kv[1])) if vals else (0, mp.mpf(0))
            exact = {k: {m: c for m, c in f.items() if m == mx[0]} for k, f in fo.items()}
            res.append(dict(name=name, bc="Neumann" if bc > 0 else "Dirichlet", bulk_zero=not nonzero(fb) and fb == r2b,
                            hyp_bulk=declared(hypotheses(nv, edges, bulk)), hyp_bd=declared(hypotheses(nv, edges, dirs)),
                            edges=edges, Q=(Q if H == 1 else None),
                            r1=(r1 == fo and resid == 0), r2=(r2 == fo), keys=len(fo), mono=mx[0], value=mx[1],
                            exact={str(k): {m: str(c) for m, c in f.items()} for k, f in exact.items() if f}))
    return res


def main():
    ntarget = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    do_atlas = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    T0 = time.time()
    ok = True
    logname = "check_vanishing_atlas_cases.log" if ntarget == 0 else "check_vanishing_cases.log"
    rs = {}
    with open(os.path.join(HERE, logname), "w") as log:
        if do_atlas:
            st = atlas_check(log)
            print("[Atlas] db.json entries %d: declared zero %d (det_sum %d), of which value 0: %d; by hypothesis %s; "
                  "Z1, Z2, Z4, Z5 on all entries, Z3 on all zero entries and %d sampled nonzero entries (%d scanned)" %
                  (st["entries"], st["declared"], st["det_sum_declared"], st["declared_zero"], st["by"],
                   st["z3_scanned_nonzero"], st["z3_scanned"]))
            print("        zeros in db %d: declared %d, outside the hypotheses %d %s, of which form nonzero at a rational t: "
                  "%d; nonzero entries outside the hypotheses %d; violations (declared, value != 0) %s; %.1fs" %
                  (st["zero_total"], st["declared_zero"], st["zero_outside"], st["zero_outside_by"],
                   st.get("zero_outside_form_nonzero", 0), st["nonzero_outside"], st["bad"][:5], st["seconds"]))
            ok &= not st["bad"]
        if ntarget:
            rs = random_check(ntarget, log)
    if ntarget:
        print("[Rand] targeted instances (form at one rational t, dX_f = 0; route 2 and formula):")
    for z, s in rs.items():
        print("   %s: declared %d, form = 0: %d, formula = route 2: %d; with kappa %d, words %d, boundary dirs %d, "
              "defects %d, other hypotheses also %d | controls outside hypotheses: nonzero %d/%d "
              "%s (control still declared: %d); %.1fs" %
              (z, s["declared"], s["zero"], s["formula_eq"], s["kappa"], s["words"], s["bdry"], s["defects"],
               s["other_hyp"], s["ctrl_nonzero"], s["ctrl"], s.get("ctrl_modes", {}), s["ctrl_declared"], s["seconds"]))
        ok &= s["zero"] == s["declared"] and s["formula_eq"] == s["declared"]
    bc = bdry_counterexamples() if ntarget else []
    if bc:
        print("[Bdry] counterexamples on the theta graph 0-1-2, 0-3-2 + root edge (1,4), X_f = 0, t = (1,...,6), "
              "kappa = 0, Sum m_a = 4 < N - 1 = 5 (form level):")
    for r in bc:
        print("   %s-fail %-9s bulk (no boundary) declared %s, bulk form = 0: %s | boundary: declared %s, route1 = formula "
              "%s, route2 = formula %s, (U,Phi) keys %d, coefficient of dt-mask %s = %s" %
              (r["name"], r["bc"], r["hyp_bulk"], r["bulk_zero"], r["hyp_bd"], r["r1"], r["r2"], r["keys"],
               bin(r["mono"]), mp_str(r["value"])))
        print("      edges %s, series class %s; exact coefficient: %s" % (r["edges"], r["Q"], r["exact"]))
        ok &= r["bulk_zero"] and r["r1"] and r["r2"] and abs(r["value"]) > 1e-20 and not r["hyp_bd"]
    print("check_vanishing %s; %.1fs" % ("PASS" if ok else "FAIL", time.time() - T0))
    return 0 if ok else 1


def mp_str(x):
    import mpmath as mp
    return mp.nstr(x, 20)


if __name__ == "__main__":
    sys.exit(main())
