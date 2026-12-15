r"""Hypotheses (Z0)-(Z6) of Theorem thm:unifvanish (UNIFIED.md section 3).  Exact over Q(i).

Data: nv, edges, dirs (mixed.py direction specs), fixed positions X_f = 0, dX_f = 0 (all fixed values must be 0).
Class of F (frozenset): C_F = {a not in boundary: V^a_f = F};  Gamma_F = Gamma / F (F -> root r_F);
B_F = B[:, V \ F] (grounded incidence of Gamma_F);  n_F = N - |V \ F|;  l_F(S) = |S| - rk B_F[S, :];
families of C_F: lambda^a (hol), kappa^a (real) as vectors on V(Gamma_F) (root value = -sum).
"""
from fractions import Fraction as Fr
from itertools import combinations

from mixed import QI, rank_rows, signed_incidence, chi


def is_zero_val(x):
    if isinstance(x, tuple):
        return all(QI.of(y) == 0 for y in x)
    return QI.of(x) == 0


def classes(nv, dirs):
    cl = {}
    for a, d in enumerate(dirs):
        if d.get("eta") is None:
            cl.setdefault(frozenset(d["fixed"]), []).append(a)
    return cl


def family(nv, d, F):
    """vector on V(Gamma_F): {v: value} for v in V \\ F, key 'r' = root value."""
    vec = {v: QI.of(d["source"].get(v, 0)) for v in range(nv) if v not in F}
    vec["r"] = -sum(vec.values(), QI(0))
    return vec


def gamma_F_vertices(edges, S, F):
    vs = set()
    for e in S:
        for x in edges[e]:
            vs.add("r" if x in F else x)
    return vs


def comps_F(edges, S, F):
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            x = par[x]
        return x
    for e in S:
        a, b = edges[e]
        a = "r" if a in F else a
        b = "r" if b in F else b
        par[f(a)] = f(b)
    out = {}
    for x in list(par):
        out.setdefault(f(x), set()).add(x)
    return list(out.values())


def internal(vec, edges, S, F):
    VS = gamma_F_vertices(edges, S, F)
    if any(vec[x] != 0 for x in vec if x not in VS):
        return False
    for comp in comps_F(edges, S, F):
        if sum((vec[x] for x in comp), QI(0)) != 0:
            return False
    return True


def lin_dependent(vecs, keys):
    """vectors over Q(i): rank < len(vecs)."""
    rows = [[v[k] for k in keys] for v in vecs]
    rk = 0
    ncol = len(keys)
    M = [list(r) for r in rows]
    for c in range(ncol):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk < len(vecs)


def left_kernel_cols(B, rows, cols):
    """basis (rational) of {c in Q^rows : c^T B[rows, cols] = 0}; returns list of dict e -> Fr."""
    from check_boundary import left_kernel
    Bsub = [[B[e][v] for v in cols] for e in rows]
    C = left_kernel(Bsub, list(range(len(cols))), len(rows))
    return [{rows[i]: c[i] for i in range(len(rows))} for c in C]


def series_classes(edges, F, nv):
    """non-bridge edges of Gamma_F grouped by C_F columns equal up to sign."""
    N = len(edges)
    B = signed_incidence(nv, edges, [1] * N)
    cols = [v for v in range(nv) if v not in F]
    C = left_kernel_cols(B, list(range(N)), cols)
    colv = {e: tuple(c[e] for c in C) for e in range(N)}
    groups = []
    for e in range(N):
        ce = colv[e]
        if not any(ce):
            continue
        neg = tuple(-x for x in ce)
        for g in groups:
            if colv[g[0]] in (ce, neg):
                g.append(e)
                break
        else:
            groups.append([e])
    return groups


def series_source(vec, edges, Q, F, nv):
    """vec = B_F^T j with supp j in Q  (solvability over Q(i))."""
    cols = [v for v in range(nv) if v not in F]
    B = signed_incidence(nv, edges, [1] * len(edges))
    # columns of B_F^T restricted to Q: matrix (cols x Q); augmented with vec
    M = [[QI(B[e][v]) for e in Q] for v in cols]
    aug = [row + [vec[v]] for row, v in zip(M, cols)]

    def rank(Mx):
        Mx = [list(r) for r in Mx]
        rk = 0
        for c in range(len(Mx[0]) if Mx else 0):
            p = next((i for i in range(rk, len(Mx)) if Mx[i][c] != 0), None)
            if p is None:
                continue
            Mx[rk], Mx[p] = Mx[p], Mx[rk]
            for i in range(len(Mx)):
                if i != rk and Mx[i][c] != 0:
                    f = Mx[i][c] / Mx[rk][c]
                    Mx[i] = [x - f * y for x, y in zip(Mx[i], Mx[rk])]
            rk += 1
        return rk
    return rank(M) == rank(aug)


def qrank(rows, ncol):
    M = [[QI.of(x) for x in r] for r in rows]
    rk = 0
    for c in range(ncol):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def delta(k, m):
    """Delta(k, m) = C(k,2) - C((k-m)_+, 2): forced S-degree from k S-internal families, m = n_F - l_F(S) rows off S."""
    c2 = lambda x: x * (x - 1) // 2 if x > 1 else 0
    return c2(k) - c2(max(k - m, 0))


def m_of(nv, N, d):
    return N - sum(1 for v in range(nv) if v not in d["fixed"])


def hypotheses(nv, edges, dirs, want=None):
    """returns dict Zk -> witness (or None) for k = 0..5 (Theorem thm:unifvanish).  Requires X_f = 0."""
    N = len(edges)
    for d in dirs:
        assert all(is_zero_val(x) for x in d["fixed"].values()), "X_f = 0 required"
    out = {k: None for k in ("Z0", "Z1", "Z2", "Z3", "Z4", "Z5")}
    # Z0 degenerate data: an edge inside V^a_f (theta^a_e = 0), or an odd boundary vertex without momentum (c^a_v = 0)
    for a, d in enumerate(dirs):
        for e, (p, q) in enumerate(edges):
            if p in d["fixed"] and q in d["fixed"]:
                out["Z0"] = (a, "edge", e)
                break
        if out["Z0"]:
            break
        if d.get("eta") is not None:
            for e, (p, q) in enumerate(edges):
                if (p in d["fixed"]) != (q in d["fixed"]) and d["eta"][e] == (1 if q not in d["fixed"] else -1):
                    out["Z0"] = (a, "wall edge", e)
                    break
            if out["Z0"]:
                break
            for v in range(nv):
                if v not in d["fixed"] and QI.of(d["source"].get(v, 0)) == 0 and chi(nv, edges, d["eta"], v) > 0:
                    out["Z0"] = (a, "odd", v)
                    break
        if out["Z0"]:
            break
    # Z1 parity (boundary allowed)
    for a, d in enumerate(dirs):
        if d["kind"] == "real" and all(QI.of(x) == 0 for x in d["source"].values()) and m_of(nv, N, d) % 2 == 1:
            out["Z1"] = (a, "kappa=0, m odd")
            break
    B = signed_incidence(nv, edges, [1] * N)
    cdata = []
    for F, members in classes(nv, dirs).items():
        cols = [v for v in range(nv) if v not in F]
        if cols and rank_rows(B, list(range(N)), cols) < len(cols):
            continue  # A_F singular: (H1) fails, form = 0 trivially; not counted
        nF = N - len(cols)
        reals = [a for a in members if dirs[a]["kind"] == "real"]
        hols = [a for a in members if dirs[a]["kind"] == "hol"]
        DF = len(members)
        kz = [a for a in reals if all(QI.of(x) == 0 for x in dirs[a]["source"].values())]
        if len(kz) >= 2 and nF >= 1 and out["Z2"] is None:
            out["Z2"] = (sorted(F), kz[:2])
        fams = {a: family(nv, dirs[a], F) for a in members}
        cdata.append((F, cols, nF, DF, hols, reals, fams))
        if len(hols) >= 1 and nF >= 1 and out["Z4"] is None:
            keys = list(fams[hols[0]].keys())
            if lin_dependent([fams[a] for a in hols], keys):
                out["Z4"] = (sorted(F), hols)
        # Z5 series class
        if (out["Z5"] is None and len(reals) == 1 and not dirs[reals[0]].get("eta") and len(kz) == 1 and hols
                and nF >= 2 and nF % 2 == 0):
            for Q in series_classes(edges, F, nv):
                for a in hols:
                    if series_source(fams[a], edges, Q, F, nv):
                        out["Z5"] = (sorted(F), Q, a)
                        break
                if out["Z5"]:
                    break
    # Z3 (global): for every sigma, sum_a l^sigma_a(S) + sum_F Delta(k_F(S), n_F - l_F(S)) >= |S|
    bd = [d for d in dirs if d.get("eta") is not None]
    if True:
        pre = []
        for (F, cols, nF, DF, hols, reals, fams) in cdata:
            hv = [fams[a] for a in hols]
            keys = [v for v in range(nv) if v not in F] + ["r"]
            pre.append((qrank([[f[x] for f in hv] for x in keys], len(hv)) if hv else 0, hv, keys))
        for k in range(1, N + 1):
            for S in combinations(range(N), k):
                tot = sum(lmin_bdry(nv, edges, S, d) for d in bd)
                for (F, cols, nF, DF, hols, reals, fams), (rk_full, hv, keys) in zip(cdata, pre):
                    lS = k - rank_rows(B, list(S), cols)
                    VS = gamma_F_vertices(edges, S, F)
                    cons = [[f[x] for f in hv] for x in keys if x not in VS]
                    cons += [[sum((f[x] for x in comp), QI(0)) for f in hv] for comp in comps_F(edges, S, F)]
                    kF = (rk_full - qrank(cons, len(hv)) if hv else 0) + sum(
                        1 for a in reals if internal(fams[a], edges, S, F))
                    tot += DF * lS + delta(kF, nF - lS)
                if tot >= k:
                    out["Z3"] = (S, tot)
                    break
            if out["Z3"]:
                break
    return out


def lmin_bdry(nv, edges, S, d):
    """min over sigma of l^sigma(S) = |S| - rk B^sigma_b[S,:] for a boundary direction d: per component K of S
    (vertices of V_f not merged), max_sigma rk = |V_b cap K| - [K cap V_f empty and K a tree]."""
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            x = par[x]
        return x
    for e in S:
        p, q = edges[e]
        par[f(p)] = f(q)
    comp = {}
    for x in list(par):
        comp.setdefault(f(x), set()).add(x)
    ne = {}
    for e in S:
        ne[f(edges[e][0])] = ne.get(f(edges[e][0]), 0) + 1
    rk = 0
    for r, K in comp.items():
        vb = [v for v in K if v not in d["fixed"]]
        tree = ne.get(r, 0) == len(K) - 1
        rk += len(vb) - (1 if (tree and all(v not in d["fixed"] for v in K)) else 0)
    return len(S) - rk


def declared(h):
    return [k for k, v in h.items() if v is not None]
