"""[chk] A8: Theorem A (S-internal sources), Theorem B (series class), dipole equivalence; T = 1; exact over Q.

Theorem A (A8.md): T = 1, H >= 1, D = H + 1, Gamma connected, n loops, S subset of edges, l = l(S) < n,
D l(S) >= |S| - 1;  nu S-internal :<=> supp nu in V(S), sum of nu over every component of S = 0;
two of (kappa, lambda^1, ..., lambda^H) S-internal (kappa = 0 counts)  =>  Omega^kappa_Gamma = 0.
Forms: W = U^{-H} G ^ prod_{i,r} psi^i_r,  Omega^kappa = e^{-P} U^{-1/2} W;  G = wick(-A, psibar) = i^{-n} <prod(i psibar + dpsi)>
(s02 eq-Gmu), G = Pf(A) at kappa = 0.  C = Kruskal fundamental basis (edge order); C' = adapted basis (S first).
Proof chain (A8.md section 1), per case at one rational point (t, sources) and one rational (xi, c):
  s1  C'_{re} = 0 (r < l, e not in S);  C' = g C, g integral, |det g| = 1;  W' = det(g)^{1-H} W  (law tested where W != 0)
  s2  E_xi[ ^_r (dM' xi)_r ] = (-2)^{n/2} Pf(A')  (hafnian of K' = C'^T M'^{-1} C'), n even
  s3  F = ^_r (mu'_r + c (dM' xi)_r) ^ prod psi'^i_r :  deg_S F >= D l
  s4  [ (dM' xi)_r ]_R = (d_R X xi_o)_r,  [psi'^i_r]_R = (d_R X a^i)_r with C'^T_{oR} a^i = y^i_R  (lambda^i S-internal),
      [mu'_r]_R = (d_R X a^0)_r  (kappa S-internal);  X = sum_{e in R} t_e c_e c_e^T
  s5  b^T d_R X a - a^T d_R X b = 0 (1-forms);  ^_{r>l} (d_R X a)_r ^ ^_{r>l} (d_R X b)_r = 0
  s6  [F]_{deg_S = D l} = 0, deg_S F >= D l + 1;  deg_S (G' ^ prod psi') >= D l + 1 >= |S|
  s7  iota_E W' = 0;  W' = 0;  W = 0
Theorem B (A8.md): T = 1, kappa = 0, H >= 1, n even; Q a series class (non-bridge edges, C-columns equal up to sign);
lambda^1 = B^T j with supp j in Q; lambda^i (i >= 2) arbitrary  =>  Omega_Gamma = 0.
  b1  tree containing Q - e_1, e_1 cotree:  C_{re} = delta_{r c0} sigma_e  (e in Q)
  b2  y^1 = j + C^T l,  l = -theta M^{-1} e_{c0},  theta = sum_{e in Q} sigma_e t_e j_e
  b3  psi^1_r = -theta (dM M^{-1} e_{c0})_r  (r != c0)
  b4  Pf(A) != 0,  Pf(A) ^ ^_{r != c0} (dM M^{-1} e_{c0})_r = 0  (s05 lem:column)
  b5  W = 0 (in the b1 basis and in the Kruskal basis)
Sets:  P-atlas: (H,T) = (1,1) n = 3 (kappa != 0), 4; (2,1), (3,1) n = 2; S proper tight connected.
       P-rand: random non-admissible hosts (N > Dn + 1, no over-saturated subgraph, generic W != 0), S saturated.
       B: every series class Q and every component K (and K = Q if Q is disconnected) of: atlas (D,n) = (2,2), (2,4),
          (3,2), (4,2); atlas D2n4, D3n2 with edge 0 replaced by a path of 3 edges; two blobs joined by a cut pair.
E   dipoles on the atlas, every vertex pair: (1,1) n = 1..4, (2,1) n = 2, (3,1) n = 2; classes edge / rigid / series / free.
G   every support W, generic lambda^1 on W: (1,1) n = 2, 4; (2,1), (3,1) n = 2.
N   negative controls n1-n7.
Run from REPO:  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/dipole/check_A8.py
"""
import itertools
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "code"))
from htk import Graph, brute  # independent code for the admissible cases

rng = random.Random(20261214)


# ============================================================== exterior algebra: dict bitmask -> Fraction
def _sgn(a, b):
    s = 0
    while b:
        low = b & -b
        s += bin(a >> low.bit_length()).count("1")
        b ^= low
    return -1 if s & 1 else 1


def wedge(f, g):
    out = {}
    for ma, ca in f.items():
        for mb, cb in g.items():
            if ma & mb:
                continue
            c = ca * cb
            if _sgn(ma, mb) < 0:
                c = -c
            out[ma | mb] = out.get(ma | mb, 0) + c
    return {m: c for m, c in out.items() if c != 0}


def wedge_all(fs):
    out = {0: Fr(1)}
    for f in fs:
        out = wedge(out, f)
        if not out:
            return {}
    return out


def add(f, g, s=1):
    out = dict(f)
    for m, v in g.items():
        out[m] = out.get(m, 0) + s * v
    return {m: v for m, v in out.items() if v != 0}


def scale(f, c):
    return {m: v * c for m, v in f.items() if v * c != 0}


def one(coeffs):
    return {1 << e: Fr(c) for e, c in enumerate(coeffs) if c != 0}


def popc(m):
    return bin(m).count("1")


def sdeg_min(f, Smask):
    return min((popc(m & Smask) for m in f), default=None)


def sdeg_part(f, Smask, k):
    return {m: v for m, v in f.items() if popc(m & Smask) == k}


def restrict(f, mask):
    return {m: v for m, v in f.items() if m & ~mask == 0}


def iota(f, vec):
    out = {}
    for m, c in f.items():
        p = 0
        for e in range(m.bit_length()):
            if m >> e & 1:
                if vec[e] != 0:
                    v = c * vec[e]
                    out[m ^ (1 << e)] = out.get(m ^ (1 << e), 0) + (-v if p % 2 else v)
                p += 1
    return {m: v for m, v in out.items() if v != 0}


# ============================================================== linear algebra over Q
def solve(A, Bc):
    n = len(A)
    M = [[Fr(x) for x in A[i]] + [Fr(x) for x in Bc[i]] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def inverse(A):
    return solve(A, [[int(i == j) for j in range(len(A))] for i in range(len(A))])


def det(A):
    n = len(A)
    M = [[Fr(x) for x in r] for r in A]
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


def matmul(A, B):
    return [[sum((Fr(A[i][k]) * B[k][j] for k in range(len(B))), Fr(0)) for j in range(len(B[0]))] for i in range(len(A))]


def T(A):
    return [list(r) for r in zip(*A)]


# ============================================================== graphs
def components(vs, es):
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in es:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    comp = {}
    for v in vs:
        comp.setdefault(f(v), []).append(v)
    return list(comp.values())


def sub_data(edges, S):
    """(l(S), V(S), components of S as vertex lists)."""
    es = [edges[e] for e in S]
    vs = sorted({v for ab in es for v in ab})
    comps = components(vs, es)
    return len(es) - len(vs) + len(comps), vs, comps


def basis(nv, edges, first=()):
    """Kruskal tree taking edges `first` first; fundamental cycles of the cotree edges in the same order."""
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    order = list(first) + [e for e in range(len(edges)) if e not in first]
    tree = []
    for e in order:
        a, b = edges[e]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
            tree.append(e)
    adj = {v: [] for v in range(nv)}
    for e in tree:
        a, b = edges[e]
        adj[a].append((b, e, 1))
        adj[b].append((a, e, -1))
    C = []
    for c in [e for e in order if e not in tree]:
        a, b = edges[c]
        prev, st = {b: None}, [b]
        while st:
            v = st.pop()
            if v == a:
                break
            for (u, e, s) in adj[v]:
                if u not in prev:
                    prev[u] = (v, e, s)
                    st.append(u)
        row = [0] * len(edges)
        row[c] = 1
        v = a
        while prev[v] is not None:
            u, e, s = prev[v]
            row[e] += s
            v = u
        C.append(row)
    return C


def potentials(nv, edges, t, nu):
    """nu: list over vertices (sum 0) -> (y_e, phi_v): Kirchhoff current and potential (root nv-1 grounded)."""
    g = nv - 1
    L = [[Fr(0)] * g for _ in range(g)]
    for e, (a, b) in enumerate(edges):
        c = 1 / t[e]
        if a < g:
            L[a][a] += c
        if b < g:
            L[b][b] += c
        if a < g and b < g:
            L[a][b] -= c
            L[b][a] -= c
    phi = [r[0] for r in solve(L, [[nu[v]] for v in range(g)])] + [Fr(0)]
    return [(phi[a] - phi[b]) / t[e] for e, (a, b) in enumerate(edges)], phi


def Mmat(C, t):
    return [[sum((t[e] * C[r][e] * C[s][e] for e in range(len(t)) if C[r][e] and C[s][e]), Fr(0))
             for s in range(len(C))] for r in range(len(C))]


def dM_forms(C, N):
    return [[one([C[r][e] * C[s][e] for e in range(N)]) for s in range(len(C))] for r in range(len(C))]


def A_forms(C, t):
    n, N = len(C), len(t)
    Mi = inverse(Mmat(C, t))
    dM = dM_forms(C, N)
    A = [[{} for _ in range(n)] for _ in range(n)]
    for r in range(n):
        for s in range(r + 1, n):
            acc = {}
            for a in range(n):
                for b in range(n):
                    if Mi[a][b] != 0:
                        acc = add(acc, wedge(dM[r][a], dM[b][s]), -Fr(1, 2) * Mi[a][b])
            A[r][s], A[s][r] = acc, scale(acc, -1)
    return A


def wick(A, mean, idx=None):
    """Pf(A) (mean None) or Gaussian moment with mean: sum over partial matchings."""
    idx = list(range(len(A))) if idx is None else idx
    if not idx:
        return {0: Fr(1)}
    i0, rest = idx[0], idx[1:]
    out = {} if mean is None else wedge(mean[i0], wick(A, mean, rest))
    for j in range(len(rest)):
        if A[i0][rest[j]]:
            out = add(out, wedge(A[i0][rest[j]], wick(A, mean, rest[:j] + rest[j + 1:])), -1 if j % 2 else 1)
    return out


def flow_form(C, flow, rows=None):
    rows = range(len(C)) if rows is None else rows
    return [one([C[r][e] * flow[e] for e in range(len(flow))]) for r in rows]


def W_form(nv, edges, t, lams, C, kappa=None):
    """W = U^{-H} G ^ prod_{i,r} psi^i_r, G = wick(-A, psibar) (Pf(A) at kappa = 0). lams: H source vectors."""
    N = len(edges)
    U = det(Mmat(C, t))
    A = A_forms(C, t)
    if kappa is None or all(k == 0 for k in kappa):
        G = wick(A, None)
    else:
        wb, _ = potentials(nv, edges, t, kappa)
        G = wick([[scale(a, -1) for a in row] for row in A], flow_form(C, wb))
    psis = []
    for lam in lams:
        y, _ = potentials(nv, edges, t, lam)
        psis += flow_form(C, y)
    return scale(wedge(G, wedge_all(psis)), 1 / U ** len(lams)), U


def top_coeff(W, t):
    """W = D iota_E vol (N = Dn + 1): D = (-1)^{N-1} W[all but N-1] / t_{N-1}."""
    N = len(t)
    m = ((1 << N) - 1) ^ (1 << (N - 1))
    return (-1) ** (N - 1) * W.get(m, Fr(0)) / t[N - 1]


def internal(nu, comps):
    inside = {v for c in comps for v in c}
    return all(nu[v] == 0 for v in range(len(nu)) if v not in inside) and all(sum(nu[v] for v in c) == 0 for c in comps)


def rnd_t(N):
    return [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(N)]


def rnd_on(nv, W):
    """generic balanced source supported on W (|W| >= 2)."""
    W = list(W)
    nu = [Fr(0)] * nv
    for v in W[:-1]:
        nu[v] = Fr(rng.choice([-1, 1]) * rng.randint(1, 9), rng.randint(1, 5))
    nu[W[-1]] = -sum(nu)
    return nu


def dipole(nv, p, q):
    nu = [Fr(0)] * nv
    nu[p], nu[q] = Fr(1), Fr(-1)
    return nu


def atlas(D, n):
    gs = json.load(open(os.path.join(REPO, "subject", "atlas", "graphs.json")))["graphs"]
    return [(g["id"], g["nv"], [tuple(e) for e in g["edges"]]) for g in gs if g["D"] == D and g["n"] == n]


def tight_sets(nv, edges, D, n):
    """proper connected induced S with |S| = D l(S) + 1 (vertex set, edge list)."""
    out = []
    for k in range(2, nv):
        for Wv in itertools.combinations(range(nv), k):
            Ws = set(Wv)
            S = [e for e, (a, b) in enumerate(edges) if a in Ws and b in Ws]
            if not S:
                continue
            l, vs, comps = sub_data(edges, S)
            if len(comps) == 1 and len(vs) == k and len(S) == D * l + 1 and l < n:
                out.append((Wv, S))
    return out


def rigid_pair(tsets, W):
    return any(set(W) <= set(Wv) for Wv, _ in tsets)


# ============================================================== proof chain on one case
def chain(nv, edges, S, H, lams, kappa, t):
    """Returns dict of step results for Theorem A on (Gamma, S, sources)."""
    N = len(edges)
    D = H + 1
    l, vs, comps = sub_data(edges, S)
    n = N - nv + 1
    Smask = sum(1 << e for e in S)
    Rmask = ((1 << N) - 1) ^ Smask
    R = [e for e in range(N) if not Smask >> e & 1]
    res = {}
    C = basis(nv, edges)
    Cp = basis(nv, edges, first=S)
    # s1 adapted basis and the basis law
    ok = all(Cp[r][e] == 0 for r in range(l) for e in R)
    CCt = matmul(C, T(C))
    g = matmul(matmul(Cp, T(C)), inverse(CCt))
    ok = ok and all(x.denominator == 1 for row in g for x in row) and matmul(g, C) == [[Fr(x) for x in r] for r in Cp]
    dg = det(g)
    ok = ok and abs(dg) == 1
    W, U = W_form(nv, edges, t, lams, C, kappa)
    Wp, Up = W_form(nv, edges, t, lams, Cp, kappa)
    law = Wp == scale(W, dg ** (1 - H))
    res["s1"] = ok and law and Up == dg ** 2 * U
    res["W!=0"] = bool(W)
    # s2 Wick representation of Pf(A') (kappa = 0, n even): hafnian of K'
    Mp = Mmat(Cp, t)
    Mpi = inverse(Mp)
    Ap = A_forms(Cp, t)
    if n % 2 == 0:
        K = matmul(matmul(T(Cp), Mpi), Cp)

        def haf(ix):
            if not ix:
                return Fr(1)
            a, rest = ix[0], ix[1:]
            return sum((K[a][rest[j]] * haf(rest[:j] + rest[j + 1:]) for j in range(len(rest))), Fr(0))
        Ewick = {}
        for J in itertools.combinations(range(N), n):
            dj = det([[Cp[r][e] for e in J] for r in range(n)])
            if dj:
                Ewick[sum(1 << e for e in J)] = dj * haf(list(J))
        Ewick = {m: v for m, v in Ewick.items() if v != 0}
        res["s2"] = Ewick == scale(wick(Ap, None), Fr(-2) ** (n // 2))
    else:
        res["s2"] = None
    # pointwise families
    xi = [Fr(rng.choice([-1, 1]) * rng.randint(1, 9), rng.randint(1, 4)) for _ in range(n)]
    cc = Fr(rng.randint(1, 5), rng.randint(1, 3))
    dMp = dM_forms(Cp, N)
    dMxi = []
    for r in range(n):
        acc = {}
        for s in range(n):
            acc = add(acc, scale(dMp[r][s], xi[s]))
        dMxi.append(acc)
    if kappa is None or all(k == 0 for k in kappa):
        mu = [{} for _ in range(n)]
        wb = [Fr(0)] * N
    else:
        wb, _ = potentials(nv, edges, t, kappa)
        mu = flow_form(Cp, wb)
    Tfam = [add(mu[r], scale(dMxi[r], cc)) for r in range(n)]
    ys = [potentials(nv, edges, t, lam)[0] for lam in lams]
    hol = [flow_form(Cp, y) for y in ys]
    F = wedge_all(Tfam + [f for fam in hol for f in fam])
    dmin = sdeg_min(F, Smask)
    res["s3"] = dmin is None or dmin >= D * l
    # s4 R-parts; families of type d_R X a
    o = list(range(l, n))
    CoR = [[Cp[r][e] if e in R else 0 for e in range(N)] for r in o]
    dRX = [[one([CoR[i][e] * CoR[j][e] for e in range(N)]) for j in range(len(o))] for i in range(len(o))]

    def dRX_apply(a):
        out = []
        for i in range(len(o)):
            acc = {}
            for j in range(len(o)):
                acc = add(acc, scale(dRX[i][j], a[j]))
            out.append(acc)
        return out

    def loopvec(flow):
        """a with C'^T_{oR} a = flow_R, or None."""
        G2 = [[sum((Fr(CoR[i][e] * CoR[j][e]) for e in R), Fr(0)) for j in range(len(o))] for i in range(len(o))]
        rhs = [[sum((CoR[i][e] * flow[e] for e in R), Fr(0))] for i in range(len(o))]
        a = [x[0] for x in solve(G2, rhs)] if o else []
        ok = all(sum((CoR[i][e] * a[i] for i in range(len(o))), Fr(0)) == flow[e] for e in R)
        return a if ok else None
    s4 = all(restrict(Tfam[r], Rmask) == add(restrict(mu[r], Rmask), scale(dRX_apply(xi[l:])[r - l], cc)) for r in o)
    fams = []  # (name, vector a) with R-part = d_R X a
    a0 = loopvec(wb) if any(wb) else [Fr(0)] * len(o)
    if a0 is not None:
        fams.append(("T", [a0[i] + cc * xi[l + i] for i in range(len(o))]))
        s4 = s4 and all(restrict(Tfam[r], Rmask) == dRX_apply(fams[-1][1])[r - l] for r in o)
    for i, y in enumerate(ys):
        a = loopvec(y)
        if a is not None:
            fams.append(("h%d" % (i + 1), a))
            s4 = s4 and all(restrict(hol[i][r], Rmask) == dRX_apply(a)[r - l] for r in o)
    res["s4"] = s4
    res["fams"] = len(fams)
    # s5 reciprocity
    s5 = None
    if len(fams) >= 2 and o:
        a, b = fams[0][1], fams[1][1]
        Xa, Xb = dRX_apply(a), dRX_apply(b)
        rel = {}
        for i in range(len(o)):
            rel = add(rel, scale(Xa[i], b[i]))
            rel = add(rel, scale(Xb[i], -a[i]))
        s5 = not rel and not wedge_all(Xa + Xb)
    res["s5"] = s5
    # s6 lowest S-degree part vanishes pointwise; after expectation
    res["s6p"] = not sdeg_part(F, Smask, D * l)
    full = wedge(scale(Wp, Up ** H), {0: Fr(1)})  # G' ^ prod psi'
    dfull = sdeg_min(full, Smask)
    res["s6"] = dfull is None or dfull >= D * l + 1
    # s7 basic, zero
    E = [t[e] for e in range(N)]
    res["s7"] = (not iota(Wp, E)) and (not Wp) and (not W)
    res["l"], res["S"], res["n"] = l, len(S), n
    return res


# ============================================================== Theorem B (series class)
def series_classes(nv, edges):
    """non-bridge edges grouped by C-column up to sign; each class with its connected components (edge lists)."""
    C = basis(nv, edges)
    N = len(edges)
    cls = {}
    for e in range(N):
        col = tuple(C[r][e] for r in range(len(C)))
        if not any(col):
            continue
        k = next(x for x in col if x)
        key = tuple(x * (1 if k > 0 else -1) for x in col)
        cls.setdefault(key, []).append(e)
    out = []
    for Q in cls.values():
        vs = sorted({v for e in Q for v in edges[e]})
        comps = components(vs, [edges[e] for e in Q])
        Ks = [[e for e in Q if edges[e][0] in c] for c in comps]
        out.append((Q, Ks))
    return out


def series_cover(edges, classes, W):
    return any(set(W) <= {v for e in K for v in edges[e]} for Q, Ks in classes for K in Ks)


def thmB_case(nv, edges, Q, K, H, t):
    """Theorem B: lambda^1 = div j, supp j in K (K subset of the series class Q); lambda^i (i >= 2) arbitrary."""
    N, n = len(edges), len(edges) - nv + 1
    e1 = K[0]
    order = [e for e in Q if e != e1] + [e for e in range(N) if e not in Q]
    C = basis(nv, edges, first=order)
    c0 = n - 1
    res = {"b1": all(C[r][e] == 0 for r in range(n - 1) for e in Q) and all(abs(C[c0][e]) == 1 for e in Q)}
    j = [Fr(0)] * N
    for e in K:
        j[e] = Fr(rng.choice([-1, 1]) * rng.randint(1, 9), rng.randint(1, 4))
    lam1 = [Fr(0)] * nv
    for e, (a, b) in enumerate(edges):
        lam1[a] += j[e]
        lam1[b] -= j[e]
    lams = [lam1] + [rnd_on(nv, range(nv)) for _ in range(H - 1)]
    Mi = inverse(Mmat(C, t))
    theta = sum(C[c0][e] * t[e] * j[e] for e in Q)
    ell = [-theta * Mi[r][c0] for r in range(n)]
    y, _ = potentials(nv, edges, t, lam1)
    res["b2"] = all(y[e] == j[e] + sum(C[r][e] * ell[r] for r in range(n)) for e in range(N))
    psi1 = flow_form(C, y)
    dM = dM_forms(C, N)
    dMw = []
    for r in range(n):
        acc = {}
        for s in range(n):
            acc = add(acc, scale(dM[r][s], Mi[s][c0]))
        dMw.append(acc)
    res["b3"] = all(psi1[r] == scale(dMw[r], -theta) for r in range(n) if r != c0)
    Pf = wick(A_forms(C, t), None)
    res["b4"] = bool(Pf) and not wedge(Pf, wedge_all([dMw[r] for r in range(n) if r != c0]))
    W, U = W_form(nv, edges, t, lams, C)
    W0, _ = W_form(nv, edges, t, lams, basis(nv, edges))
    res["b5"] = not W and not W0
    return res


def subdivide(nv, edges, e, k):
    """replace edge e = (a, b) by a path a - x_1 - ... - x_k - b (new vertices nv, ..., nv + k - 1)."""
    a, b = edges[e]
    path = [a] + list(range(nv, nv + k)) + [b]
    new = [edges[f] for f in range(len(edges)) if f != e] + [(path[i], path[i + 1]) for i in range(k + 1)]
    return nv + k, new


# ============================================================== sets
def no_oversat(nv, edges, D):
    for k in range(2, nv + 1):
        for Wv in itertools.combinations(range(nv), k):
            Ws = set(Wv)
            S = [e for e, (a, b) in enumerate(edges) if a in Ws and b in Ws]
            if S:
                l, _, _ = sub_data(edges, S)
                if D * l >= len(S):
                    return False
    return True


def saturated_sets(nv, edges, D, n, cap=200000):
    out = []
    N = len(edges)
    for k in range(1, N):
        for S in itertools.combinations(range(N), k):
            l, vs, comps = sub_data(edges, S)
            if len(comps) == 1 and D * l == len(S) - 1 and l < n:
                out.append(list(S))
    return out


def random_host(D, n, extra):
    """connected simple graph, N = Dn + 1 + extra, nv = N - n + 1, min degree >= 2, no over-saturated S,
    generic W != 0 at a rational point (H = D - 1)."""
    H = D - 1
    N = D * n + 1 + extra
    nv = N - n + 1
    pairs = list(itertools.combinations(range(nv), 2))
    for _ in range(4000):
        edges = rng.sample(pairs, N)
        deg = [0] * nv
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        if min(deg) < 2 or len(components(range(nv), edges)) != 1 or not no_oversat(nv, edges, D):
            continue
        t = rnd_t(N)
        lams = [rnd_on(nv, range(nv)) for _ in range(H)]
        W, _ = W_form(nv, edges, t, lams, basis(nv, edges), rnd_on(nv, range(nv)) if n % 2 else None)
        if W:
            return nv, edges
    return None


def fmt(c):
    return " ".join("%s %d/%d" % (k, v[0], v[1]) for k, v in c.items())


def tally(acc, res, keys):
    for k in keys:
        if res[k] is None:
            continue
        a = acc.setdefault(k, [0, 0])
        a[0] += bool(res[k])
        a[1] += 1


KEYS = ["s1", "s2", "s3", "s4", "s5", "s6p", "s6", "s7"]
BKEYS = ["b1", "b2", "b3", "b4", "b5"]


def main():
    t0 = time.time()
    print("check_A8.py  (Theorems A, B and the dipole equivalence, T = 1; exact over Q at rational points)")
    tot = {}
    ncase = 0
    # ---------------------------------------------------------------- P-atlas
    for (H, n, kinds) in [(1, 4, ["dip", "gen", "kint"]), (1, 3, ["kint"]), (2, 2, ["dip", "kint", "h12"]), (3, 2, ["dip"])]:
        D = H + 1
        acc, cnt, t1 = {}, 0, time.time()
        for gid, nv, edges in atlas(D, n):
            for Wv, S in tight_sets(nv, edges, D, n):
                for kind in kinds:
                    t = rnd_t(len(edges))
                    p, q = rng.sample(list(Wv), 2)
                    lam1 = dipole(nv, p, q) if kind in ("dip", "kint") else rnd_on(nv, Wv)
                    lams = [lam1] + [rnd_on(nv, range(nv)) for _ in range(H - 1)]
                    kappa = rnd_on(nv, Wv) if kind == "kint" else None
                    if kind == "h12":
                        lams = [dipole(nv, p, q), rnd_on(nv, Wv)]
                        kappa = rnd_on(nv, range(nv))
                    res = chain(nv, edges, S, H, lams, kappa, t)
                    tally(acc, res, KEYS)
                    cnt += 1
        for k, v in acc.items():
            a = tot.setdefault(k, [0, 0])
            a[0] += v[0]
            a[1] += v[1]
        ncase += cnt
        print("P-atlas (H,T)=(%d,1) n=%d sources %s: cases %d; %s; %.1f s" % (H, n, "/".join(kinds), cnt, fmt(acc), time.time() - t1))
    # ---------------------------------------------------------------- P-rand
    for (H, n, extra, nh) in [(1, 2, 1, 6), (1, 2, 2, 6), (1, 4, 1, 4), (1, 3, 1, 4), (2, 2, 1, 4)]:
        D = H + 1
        acc, cnt, t1 = {}, 0, time.time()
        for _ in range(nh):
            host = random_host(D, n, extra)
            if host is None:
                continue
            nv, edges = host
            sats = saturated_sets(nv, edges, D, n)
            for S in rng.sample(sats, min(4, len(sats))):
                l, vs, comps = sub_data(edges, S)
                t = rnd_t(len(edges))
                lams = [rnd_on(nv, vs)] + [rnd_on(nv, range(nv)) for _ in range(H - 1)]
                kappa = rnd_on(nv, vs) if n % 2 else None
                res = chain(nv, edges, S, H, lams, kappa, t)
                tally(acc, res, KEYS)
                cnt += 1
        for k, v in acc.items():
            a = tot.setdefault(k, [0, 0])
            a[0] += v[0]
            a[1] += v[1]
        ncase += cnt
        print("P-rand (H,T)=(%d,1) n=%d N=Dn+1+%d %s: cases %d; %s; %.1f s"
              % (H, n, extra, "kappa S-internal" if n % 2 else "kappa=0", cnt, fmt(acc), time.time() - t1))
    print("P total: cases %d; %s" % (ncase, fmt(tot)))

    # ---------------------------------------------------------------- B: Theorem B
    print()
    btot, bn = {}, 0
    hosts = []
    for (D, n) in [(2, 2), (2, 4), (3, 2), (4, 2)]:
        hosts += [("atlas D%dn%d" % (D, n), D - 1, nv, edges) for gid, nv, edges in atlas(D, n)]
    for gid, nv, edges in atlas(2, 4):
        hosts.append(("atlas D2n4, edge 0 -> path of 3 edges", 1, *subdivide(nv, edges, 0, 2)))
    for gid, nv, edges in atlas(3, 2):
        hosts.append(("atlas D3n2, edge 0 -> path of 3 edges", 2, *subdivide(nv, edges, 0, 2)))
    # two blobs X = K4 - e (vertices 0-3), Y = triangle (4-6), joined by two edges g, h
    X = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]
    Y = [(4, 5), (4, 6), (5, 6)]
    for g, h in [((0, 4), (3, 5)), ((1, 4), (2, 5)), ((1, 4), (3, 6))]:
        hosts.append(("two blobs joined by a cut pair", 1, 7, X + Y + [g, h]))
    for name in dict.fromkeys(h[0] for h in hosts):
        acc, cnt, gen = {}, 0, [0, 0]
        for nm, H, nv, edges in hosts:
            if nm != name:
                continue
            N = len(edges)
            W, _ = W_form(nv, edges, rnd_t(N), [rnd_on(nv, range(nv)) for _ in range(H)], basis(nv, edges))
            gen[0] += bool(W)
            gen[1] += 1
            for Q, Ks in series_classes(nv, edges):
                for K in (Ks + [Q] if len(Ks) > 1 else Ks):
                    res = thmB_case(nv, edges, Q, K, H, rnd_t(N))
                    tally(acc, res, BKEYS)
                    cnt += 1
        for k, v in acc.items():
            a = btot.setdefault(k, [0, 0])
            a[0] += v[0]
            a[1] += v[1]
        bn += cnt
        print("B %s: hosts %d (generic W != 0: %d/%d); (Q, K) cases %d; %s" % (name, gen[1], gen[0], gen[1], cnt, fmt(acc)))
    print("B total: cases %d; %s" % (bn, fmt(btot)))

    # ---------------------------------------------------------------- E: equivalence on the atlas (dipoles)
    print()
    etot = {}
    for (H, n) in [(1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (3, 2)]:
        D = H + 1
        tab, t1, hchk = {}, time.time(), [0, 0]
        for gid, nv, edges in atlas(D, n):
            ts = tight_sets(nv, edges, D, n)
            cls = series_classes(nv, edges)
            C = basis(nv, edges)
            adj = {frozenset(e) for e in edges}
            for p, q in itertools.combinations(range(nv), 2):
                rig = rigid_pair(ts, (p, q))
                ser = series_cover(edges, cls, (p, q))
                vals = []
                for k in range(1 if (rig or ser) and n % 2 == 0 else 2):
                    t = rnd_t(len(edges))
                    lams = [dipole(nv, p, q)] + [rnd_on(nv, range(nv)) for _ in range(H - 1)]
                    W, U = W_form(nv, edges, t, lams, C)
                    vals.append(top_coeff(W, t))
                    if n % 2 == 0 and k == 0:
                        hchk[1] += 1
                        lamh = [[lams[i][v] for i in range(H)] for v in range(nv)]
                        hd = brute.density(Graph(nv, edges), t, lamh, T=1, C=C).coeff
                        hchk[0] += hd == vals[0]
                zero = all(v == 0 for v in vals)
                cl = "edge" if frozenset((p, q)) in adj else ("rigid" if rig else ("series" if ser else "free"))
                tab[(cl, zero)] = tab.get((cl, zero), 0) + 1
        print("E (H,T)=(%d,1) n=%d: %d graphs; (pair class, Omega=0): %s; htk.brute.density agrees %d/%d; %.1f s"
              % (H, n, len(atlas(D, n)), dict(sorted(tab.items())), hchk[0], hchk[1], time.time() - t1))
        if n % 2 == 0:
            for k, v in tab.items():
                etot[k] = etot.get(k, 0) + v
    print("E total (n even): %s" % dict(sorted(etot.items())))

    # ---------------------------------------------------------------- G: converse, every support
    print()
    for (H, n) in [(1, 2), (1, 4), (2, 2), (3, 2)]:
        D = H + 1
        tab, t1 = {}, time.time()
        for gid, nv, edges in atlas(D, n):
            ts = tight_sets(nv, edges, D, n)
            cls = series_classes(nv, edges)
            C = basis(nv, edges)
            for k in range(2, nv + 1):
                for Wv in itertools.combinations(range(nv), k):
                    rig = rigid_pair(ts, Wv)
                    ser = series_cover(edges, cls, Wv)
                    vals = []
                    for _ in range(1 if rig or ser else 2):
                        t = rnd_t(len(edges))
                        lams = [rnd_on(nv, Wv)] + [rnd_on(nv, range(nv)) for _ in range(H - 1)]
                        W, U = W_form(nv, edges, t, lams, C)
                        vals.append(top_coeff(W, t))
                    key = (rig, ser, all(v == 0 for v in vals))
                    tab[key] = tab.get(key, 0) + 1
        print("G (H,T)=(%d,1) n=%d, generic lambda^1 on W: (W in V_S rigid S, W in V(K) series, Omega=0): %s; %.1f s"
              % (H, n, dict(sorted(tab.items())), time.time() - t1))

    # ---------------------------------------------------------------- N: negative controls
    print()
    nres = {}

    def rec(k, ok):
        a = nres.setdefault(k, [0, 0])
        a[0] += bool(ok)
        a[1] += 1
    for gid, nv, edges in atlas(2, 4):
        N = len(edges)
        ts = tight_sets(nv, edges, 2, 4)
        cls = series_classes(nv, edges)
        C = basis(nv, edges)
        for Wv, S in ts:
            outside = [v for v in range(nv) if v not in Wv]
            # n1: dipole p in V_S, q outside V_S, (p,q) in no proper tight S
            for p in Wv:
                for q in outside:
                    if rigid_pair(ts, (p, q)):
                        continue
                    rs = [chain(nv, edges, S, 1, [dipole(nv, p, q)], None, rnd_t(N)) for _ in range(3)]
                    rec("n1 fams<2", rs[0]["fams"] < 2)
                    rec("n1 [F]_{Dl}!=0 (some of 3 samples)", any(not r["s6p"] for r in rs))
                    rec("n1 W!=0 (some of 3 samples)", any(r["W!=0"] for r in rs))
                    break
                break
            # n3: kappa generic (not S-internal), lambda S-internal; H = 1
            lam, kap = rnd_on(nv, Wv), rnd_on(nv, range(nv))
            rs = [chain(nv, edges, S, 1, [lam], kap, rnd_t(N)) for _ in range(3)]
            rec("n3 [F]_{Dl}!=0 (some of 3 samples)", any(not r["s6p"] for r in rs))
            rec("n3 W!=0 (some of 3 samples)", any(r["W!=0"] for r in rs))
            rec("n3 s1 law", all(r["s1"] for r in rs))
        # n4: S = I (l(S) = n), lambda arbitrary: W != 0
        t = rnd_t(N)
        W, U = W_form(nv, edges, t, [rnd_on(nv, range(nv))], C)
        rec("n4 S=I W!=0", bool(W))
        # n2: S connected, D l(S) = |S| - 2, supp lambda = V(S) in no proper tight S and in no series K
        for k in range(1, N):
            found = False
            for S in itertools.combinations(range(N), k):
                l, vs, comps = sub_data(edges, S)
                if len(comps) != 1 or 2 * l != len(S) - 2 or rigid_pair(ts, vs) or series_cover(edges, cls, vs):
                    continue
                t = rnd_t(N)
                res = chain(nv, edges, list(S), 1, [rnd_on(nv, vs)], None, t)
                rec("n2 fams>=2", res["fams"] >= 2)
                rec("n2 deg_S>=Dl+1=|S|-1", res["s6"])
                rec("n2 W!=0", res["W!=0"])
                found = True
                break
            if found:
                break
        # n5: Gamma + c (c = pq, p,q in a proper tight S, non-adjacent): n + 1 odd => Pf(A_{Gamma+c}) = 0
        for Wv, S in ts:
            pr = [(p, q) for p, q in itertools.combinations(Wv, 2) if frozenset((p, q)) not in {frozenset(e) for e in edges}]
            if pr:
                p, q = pr[0]
                Cc = basis(nv, edges + [pr[0]])
                rec("n5 Pf(A_{G+c})=0 (n+1 odd)", len(Cc) % 2 == 1 and not wick(A_forms(Cc, rnd_t(N + 1)), None))
                break
        # n6: y -> y + delta on R (breaks KCL in Gamma/S): [F]_{Dl} != 0
        for Wv, S in ts[:1]:
            l, vs, comps = sub_data(edges, S)
            Smask = sum(1 << e for e in S)
            Cp = basis(nv, edges, first=S)
            t = rnd_t(N)
            y, _ = potentials(nv, edges, t, rnd_on(nv, Wv))
            y = [y[e] + (Fr(rng.randint(1, 9), 7) if not Smask >> e & 1 else 0) for e in range(N)]
            dMp = dM_forms(Cp, N)
            nz = False
            for _ in range(3):
                xi = [Fr(rng.choice([-1, 1]) * rng.randint(1, 9), 3) for _ in range(len(Cp))]
                Tf = []
                for r in range(len(Cp)):
                    acc = {}
                    for s in range(len(Cp)):
                        acc = add(acc, scale(dMp[r][s], xi[s]))
                    Tf.append(acc)
                F = wedge_all(Tf + flow_form(Cp, y))
                nz = nz or bool(sdeg_part(F, Smask, 2 * l))
            rec("n6 [F]_{Dl}!=0 (some of 3 samples)", nz)
        # n7: K = two edges at a vertex of degree >= 3 (not in one series class), supp lambda = V(K) not rigid: b1 fails, W != 0
        for v in range(nv):
            inc = [e for e, ab in enumerate(edges) if v in ab]
            if len(inc) < 3:
                continue
            e, f = inc[0], inc[1]
            Wv = sorted(set(edges[e]) | set(edges[f]))
            if rigid_pair(ts, Wv) or series_cover(edges, cls, Wv):
                continue
            res = thmB_case(nv, edges, [e, f], [e, f], 1, rnd_t(N))
            rec("n7 b1 fails", not res["b1"])
            rec("n7 W!=0", not res["b5"])
            break
    for k, v in nres.items():
        print("N %s: %d/%d" % (k, v[0], v[1]))
    print("runtime %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
