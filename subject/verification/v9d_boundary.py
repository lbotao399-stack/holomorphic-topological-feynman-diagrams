"""s04 Theorem thm:bdry (eq:bdry), Calculation calc:bdry (eq:bdrybubble). Real directions only.
LHS: direct tensor Gauss-Legendre quadrature of int_{X_b} (wedge_e P_e) e^src, P_e = p^0_e ^ ... ^ p^{D-1}_e with
the image propagators of eq:bdryprop on [0,inf) (a in boundary) and R; the integrand form is assembled from the
one-form coefficient matrix (generators: du^a_b direction-major, then dt_e, then dX^a_f), its top bulk component
is a determinant; measure pi^{-1/2} du per coordinate; [dX_b] on the left.
RHS: own implementation of eq:bdry from def:fixed / def:bdry (B^sigma, Lambda, A, E, S, Jbar, C^a by an exact
nullspace, epsilon, U^sigma = prod t det A, psibar, curvature, Wick moment G_a by ordered expansion + Pfaffians,
varsigma_fix, Phi), forms as vlib dicts (complex coefficients)."""
import itertools
import math
import random
import sys
import time
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L  # noqa: E402

np.seterr(all="ignore")
rng = random.Random(9004)
T0 = time.time()


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ LHS: direct quadrature
def lhs(nv, edges, t, dirs, nodes=40, Lbox=7.0, chunk=150000):
    """dirs: list of dicts {bdry: bool, Vf: [..], Xf: [..], kappa: [.. on Vb], eta: [.. per edge] (bdry)}.
    Returns {frozenset of non-bulk generator labels: value}; labels ('t',e), ('X',a,j)."""
    N = len(edges)
    D = len(dirs)
    Vb = [[v for v in range(nv) if v not in d["Vf"]] for d in dirs]
    bulk = [(a, v) for a in range(D) for v in Vb[a]]
    gens = [('u', a, v) for a, v in bulk] + [('t', e) for e in range(N)] + \
           [('X', a, j) for a in range(D) for j in range(len(dirs[a]["Vf"]))]
    gidx = {g: i for i, g in enumerate(gens)}
    nb = len(bulk)
    rest = gens[nb:]
    deg = D * N - nb
    subsets = list(itertools.combinations(range(len(rest)), deg))
    # quadrature nodes per bulk coordinate
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    axes = []
    for a, v in bulk:
        if dirs[a]["bdry"]:
            x = (xg + 1) / 2 * Lbox
            w = wg / 2 * Lbox
        else:
            x = xg * Lbox
            w = wg * Lbox
        axes.append((x, w * math.pi ** -0.5))
    npts = nodes ** nb
    out = np.zeros(len(subsets), dtype=complex)
    for start in range(0, npts, chunk):
        idx = np.arange(start, min(npts, start + chunk))
        P = len(idx)
        U = np.zeros((P, nb))
        W = np.ones(P, dtype=complex)
        r = idx.copy()
        for k in range(nb):
            j = r % nodes
            r //= nodes
            U[:, k] = axes[k][0][j]
            W *= axes[k][1][j]
        # vertex values per direction
        uval = []
        for a in range(D):
            ua = np.zeros((P, nv))
            for j, v in enumerate(dirs[a]["Vf"]):
                ua[:, v] = dirs[a]["Xf"][j]
            for k, (aa, v) in enumerate(bulk):
                if aa == a:
                    ua[:, v] = U[:, k]
            uval.append(ua)
        # sources
        for a in range(D):
            d = dirs[a]
            for j, v in enumerate(Vb[a]):
                kap = d["kappa"][j]
                if d["bdry"]:
                    outdeg = sum(1 for e in edges if e[0] == v)
                    chi = (-1) ** outdeg * np.prod([d["eta"][e] for e in range(N) if v in edges[e]])
                    W *= 0.5 * (np.exp(2j * kap * uval[a][:, v]) - chi * np.exp(-2j * kap * uval[a][:, v]))
                else:
                    W *= np.exp(2j * kap * uval[a][:, v])
        # one-form coefficient matrix, rows (e, a) e-major
        Mx = np.zeros((P, D * N, len(gens)))
        for e, (p, q) in enumerate(edges):
            for a in range(D):
                d = dirs[a]
                row = e * D + a
                signs = [1, -1] if d["bdry"] else [1]
                for s in signs:
                    x = uval[a][:, p] - s * uval[a][:, q]
                    wgt = t[e] ** -0.5 * np.exp(-x * x / t[e]) * (d["eta"][e] if s == -1 else 1.0)
                    for vv, c in ((p, 1.0), (q, -float(s))):
                        if vv in d["Vf"]:
                            g = gidx[('X', a, d["Vf"].index(vv))]
                        else:
                            g = gidx[('u', a, vv)]
                        Mx[:, row, g] += c * wgt
                    Mx[:, row, gidx[('t', e)]] += -wgt * x / t[e]
        for k, S in enumerate(subsets):
            cols = list(range(nb)) + [nb + i for i in S]
            out[k] += np.sum(W * np.linalg.det(Mx[:, :, cols]))
    return {frozenset(rest[i] for i in S): out[k] for k, S in enumerate(subsets)}, rest


# ------------------------------------------------------------------ RHS: eq:bdry
def nullspace_rows(Bb):
    """integer rows C with C Bb = 0 (exact)."""
    Mt = sp.Matrix(Bb.T.astype(int).tolist())
    ns = Mt.nullspace()
    rows = []
    for v in ns:
        den = sp.ilcm(*[x.q for x in v]) if len(v) else 1
        rows.append([int(x * den) for x in v])
    return rows


def rhs(nv, edges, t, dirs, rest):
    N = len(edges)
    D = len(dirs)
    lab = {g: i for i, g in enumerate(rest)}          # generator bit index
    Vb = [[v for v in range(nv) if v not in d["Vf"]] for d in dirs]
    k = sum(len(Vb[a]) for a in range(D) if dirs[a]["bdry"])
    msum = [N - len(Vb[a]) for a in range(D)]
    sign0 = (-1) ** (math.comb(N, 2) * math.comb(D, 2) + sum(msum[a] * len(Vb[ap]) for a in range(D) for ap in range(a + 1, D)))
    per_dir = []
    for a in range(D):
        d = dirs[a]
        sig_list = list(itertools.product([1, -1], repeat=N)) if d["bdry"] else [tuple([1] * N)]
        terms = []
        for sig in sig_list:
            Bs = np.zeros((N, nv))
            for e, (p, q) in enumerate(edges):
                Bs[e, p] += 1
                Bs[e, q] -= sig[e]
            Bb = Bs[:, Vb[a]]
            Bf = Bs[:, d["Vf"]]
            ti = 1.0 / np.asarray(t)
            Lam = Bs.T @ (ti[:, None] * Bs)
            bi = Vb[a]
            fi = d["Vf"]
            A = Lam[np.ix_(bi, bi)]
            if abs(np.linalg.det(A)) < 1e-12 or np.min(np.linalg.eigvalsh(A)) <= 1e-12:
                continue                              # sigma not in Sigma
            Ai = np.linalg.inv(A)
            Lbf = Lam[np.ix_(bi, fi)]
            Lff = Lam[np.ix_(fi, fi)]
            E = -Ai @ Lbf
            S = Lff - Lbf.T @ Ai @ Lbf
            kap = np.asarray(d["kappa"], float)
            Xf = np.asarray(d["Xf"], float)
            sgm = 1j * kap
            Jbar = ti * (Bb @ (Ai @ sgm) + (Bf + Bb @ E) @ Xf)
            C = nullspace_rows(Bb)
            m = N - len(bi)
            assert len(C) == m
            Cn = np.array(C, float).reshape(m, N)
            G = np.vstack([Bb.T, Cn]) if m else Bb.T
            eps = np.linalg.det(Bb.T @ Bb) / np.linalg.det(G)
            Usig = np.prod(t) * np.linalg.det(A)
            # forms
            psibar = []
            for r in range(m):
                f = {}
                for e in range(N):
                    if Cn[r, e] == 0:
                        continue
                    f[1 << lab[('t', e)]] = f.get(1 << lab[('t', e)], 0) - Cn[r, e] * Jbar[e]
                    for j, v in enumerate(fi):
                        if Bf[e, j] != 0:
                            g = 1 << lab[('X', a, j)]
                            f[g] = f.get(g, 0) + Cn[r, e] * Bf[e, j]
                psibar.append({kk: vv for kk, vv in f.items() if vv != 0})
            if m:
                M = Cn @ np.diag(t) @ Cn.T
                Mi = np.linalg.inv(M)
                dM = [[{1 << lab[('t', e)]: Cn[r, e] * Cn[s, e] for e in range(N) if Cn[r, e] * Cn[s, e] != 0}
                       for s in range(m)] for r in range(m)]
                Acurv = [[{} for _ in range(m)] for _ in range(m)]
                for r in range(m):
                    for s in range(m):
                        acc = {}
                        for x in range(m):
                            for y in range(m):
                                acc = L.fadd(acc, L.wedge(L.fscale(dM[r][x], Mi[x, y]), dM[y][s]))
                        Acurv[r][s] = L.fscale(acc, -0.5)
            Gform = {}
            for sz in range(0, m + 1, 2):
                for Ssub in itertools.combinations(range(m), sz):
                    Ss = set(Ssub)
                    order = list(Ssub) + [r for r in range(m) if r not in Ss]
                    inv = sum(1 for i in range(m) for j in range(i + 1, m) if order[i] > order[j])
                    pf = L.pfaff([[Acurv[x][y] for y in Ssub] for x in Ssub]) if sz else {0: 1}
                    term = L.wedge(pf, L.wedge_all([psibar[r] for r in range(m) if r not in Ss]))
                    Gform = L.fadd(Gform, term, (-1) ** inv)
            Phi = -Xf @ S @ Xf + 2j * kap @ (E @ Xf) - kap @ Ai @ kap
            weta = np.prod([d["eta"][e] for e in range(N) if sig[e] == -1]) if d["bdry"] else 1.0
            coef = weta * eps * Usig ** -0.5 * np.exp(Phi)
            terms.append((sig, L.fscale(Gform, coef)))
        tot = {}
        for sig, f in terms:
            tot = L.fadd(tot, f)
        per_dir.append((tot, len(terms)))
    form = {0: 1}
    for f, _ in per_dir:
        form = L.wedge(form, f)
    form = L.fscale(form, sign0 * 2.0 ** (-k))
    out = {}
    for key, v in form.items():
        out[frozenset(rest[i] for i in range(len(rest)) if key >> i & 1)] = v
    return out, [n for _, n in per_dir]


def compare(name, nv, edges, t, dirs, nodes, Lbox):
    t1 = time.time()
    lv, rest = lhs(nv, edges, t, dirs, nodes=nodes, Lbox=Lbox)
    rv, nsig = rhs(nv, edges, t, dirs, rest)
    keys = set(lv) | set(rv)
    mx = max(abs(lv.get(k, 0)) for k in keys)
    worst = max(abs(lv.get(k, 0) - rv.get(k, 0)) for k in keys)
    log("%s: |Sigma| per direction %s, %d coefficients, max|LHS| %.4g, max|LHS-RHS| %.2e (rel %.1e), GL %d nodes on box %.0f, %.0fs"
        % (name, nsig, len(keys), mx, worst, worst / mx, nodes, Lbox, time.time() - t1))
    for kk in sorted(keys, key=lambda s: sorted(map(str, s))):
        log("    %-28s LHS %s   RHS %s" % (sorted(map(str, kk)), fmt(lv.get(kk, 0)), fmt(rv.get(kk, 0))))
    return worst / mx


def fmt(z):
    return "%+.12f%+.12fi" % (z.real, z.imag)


def bubble():
    log("== calc:bdry half-space bubble 0->1->0, D=1, boundary direction, V_f empty: LHS (2D quadrature) vs eq:bdrybubble vs eq:bdry")
    edges = [(0, 1), (1, 0)]
    for eta in (1, -1):
        for (t0, t1, k0, k1) in ((0.7, 1.9, 0.0, 0.0), (1.3, 0.4, 0.0, 0.0), (0.7, 1.9, 0.6, -0.25), (2.2, 0.5, 1.1, 0.3)):
            dirs = [dict(bdry=True, Vf=[], Xf=[], kappa=[k0, k1], eta=[eta, eta])]
            lv, rest = lhs(2, edges, np.array([t0, t1]), dirs, nodes=80, Lbox=9.0)
            val = lv[frozenset()]
            closed = eta / 4 * (math.exp(-0.25 * (t0 * (k0 - k1) ** 2 + t1 * (k0 + k1) ** 2))
                                + math.exp(-0.25 * (t0 * (k0 + k1) ** 2 + t1 * (k0 - k1) ** 2)))
            rv, nsig = rhs(2, edges, np.array([t0, t1]), dirs, rest)
            log("eta=%+d t=(%.1f,%.1f) kappa=(%.2f,%.2f): LHS %s, eq:bdrybubble %.15f, eq:bdry %s, |Sigma|=%d, |LHS-closed| %.1e"
                % (eta, t0, t1, k0, k1, fmt(val), closed, fmt(rv.get(frozenset(), 0)), nsig[0], abs(val - closed)))
    # mixed eta (not covered by eq:bdrybubble): LHS vs eq:bdry
    for eta in ((1, -1), (-1, 1)):
        dirs = [dict(bdry=True, Vf=[], Xf=[], kappa=[0.4, 0.9], eta=list(eta))]
        lv, rest = lhs(2, edges, np.array([0.8, 1.4]), dirs, nodes=80, Lbox=9.0)
        rv, nsig = rhs(2, edges, np.array([0.8, 1.4]), dirs, rest)
        log("eta=%s t=(0.8,1.4) kappa=(0.4,0.9): LHS %s, eq:bdry %s" % (eta, fmt(lv[frozenset()]), fmt(rv.get(frozenset(), 0))))


def d2_examples():
    log("== thm:bdry, D=2 (two real directions) with fixed vertices: every dt, dX_f coefficient, LHS direct quadrature vs eq:bdry")
    # Example A: triangle, direction 0 boundary (V_f={2}), direction 1 bulk real (V_f={0}); X_f, kappa != 0
    edges = [(0, 1), (1, 2), (2, 0)]
    t = np.array([0.7, 1.3, 0.9])
    dirs = [dict(bdry=True, Vf=[2], Xf=[0.37], kappa=[0.6, -0.3], eta=[1, -1, -1]),
            dict(bdry=False, Vf=[0], Xf=[-0.52], kappa=[0.25, 0.8])]
    for nn in (36, 52):
        compare("A triangle, bdry={0}, V^0_f={2}, V^1_f={0}", 3, edges, t, dirs, nodes=nn, Lbox=6.5)
    r1 = compare("A triangle, bdry={0}, V^0_f={2}, V^1_f={0}", 3, edges, t, dirs, nodes=72, Lbox=6.5)
    # Example B: bigon, both directions boundary, V^0_f empty (Sigma condition), V^1_f={1}
    edges = [(0, 1), (1, 0)]
    t = np.array([0.8, 1.5])
    dirs = [dict(bdry=True, Vf=[], Xf=[], kappa=[0.45, -0.7], eta=[-1, 1]),
            dict(bdry=True, Vf=[1], Xf=[0.6], kappa=[0.35], eta=[1, 1])]
    r2 = compare("B bigon, bdry={0,1}, V^0_f={}, V^1_f={1}", 2, edges, t, dirs, nodes=60, Lbox=8.0)
    # Example C: triangle 1-2-3 with pendant edge 0-1; both directions boundary; V^0_f={3}, V^1_f={0,2,3}
    edges = [(0, 1), (1, 2), (2, 3), (3, 1)]
    t = np.array([1.1, 0.6, 0.9, 1.4])
    dirs = [dict(bdry=True, Vf=[3], Xf=[0.2], kappa=[0.3, -0.5, 0.4], eta=[1, -1, 1, -1]),
            dict(bdry=True, Vf=[0, 2, 3], Xf=[0.5, -0.3, -0.4], kappa=[0.7], eta=[-1, -1, 1, 1])]
    r3 = compare("C 4 edges, bdry={0,1}, V^0_f={3}, V^1_f={0,2,3}", 4, edges, t, dirs, nodes=26, Lbox=6.5)
    return max(r1, r2, r3)


if __name__ == "__main__":
    bubble()
    w = d2_examples()
    log("worst relative deviation (D=2 examples) %.1e" % w)
    log("total %.1fs" % (time.time() - T0))
