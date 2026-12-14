"""v9 library (independent of code/htk, subject/evaluator and the repo check scripts).

  * two-terminal series-parallel decomposition, index k of def:spindex, exact Beta reduction (own derivation:
    series  int t1^{a1-1} t2^{a2-1} f(t1+t2) = B(a1,a2) int s^{a1+a2-1} f(s),
    parallel c_i = 1/t_i: int c1^{q-a1-1} c2^{q-a2-1} g(c1+c2) = B(q-a1,q-a2) int c^{2q-a1-a2-1} g(c));
  * Hepp-sector quadrature: sector t_{s_1}<=...<=t_{s_N}=1, x_k=t_{s_k}/t_{s_{k+1}}, Jacobian prod x_k^{k-1};
    periods: Gauss-Jacobi in x_k with weight x_k^{beta_k-1}, beta_k = alpha(A_k) - q l(A_k) (U = prod x^l * Utilde,
    Utilde(0)=1, greedy tree), integrand Utilde^{-q} analytic;
    kernels: Gauss-Legendre in u_k, x_k = u_k^2 (T=1) or x_k = u_k (T=0);
  * kernel density from s02 (def:network, def:cycles, def:forms, def:kernel), numba, currents by Kirchhoff tree
    average, T=1 (n=2): Pf(A) = (-1/2) sum_{S={e<f}} det C[:,S] (C^T adj(M) C)_{ef}/U dt_e dt_f,
    general even n (exact numerator, sympy): Pf(A) = (-1/2)^{n/2} sum_S det C[:,S] Hf((C^T M^{-1} C)[S,S]) dt_S.
Validation of the densities against vlib (exact rational forms) is done in the v9 scripts."""
import itertools
import math
import os
import sys
from fractions import Fraction as Fr

import numpy as np
from numba import njit, prange
from scipy.special import roots_jacobi, roots_legendre

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vlib as L  # noqa: E402


# ------------------------------------------------------------------ graph helpers
def rank_of(nv, edges, S):
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    r = 0
    for e in S:
        a, b = edges[e]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
            r += 1
    return r


def loops_of(nv, edges, S):
    return len(S) - rank_of(nv, edges, S)


def kirchhoff_complements(nv, edges):
    return L.Graph(nv, edges).kirchhoff_monomials()


# ------------------------------------------------------------------ series-parallel structure
def _uf_components(vertices, edge_list):
    par = {v: v for v in vertices}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in edge_list:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return f


def sp_tree(edges, s, t):
    """two-terminal SP decomposition tree of the multigraph `edges` (list of (a,b)) between s and t;
    ('e',) | ('P',[children]) | ('S',[children]) or None if not two-terminal series-parallel."""
    if len(edges) == 1:
        a, b = edges[0]
        return ('e',) if {a, b} == {s, t} else None
    verts = set(v for e in edges for v in e) | {s, t}
    inner = verts - {s, t}
    direct = [e for e in edges if {e[0], e[1]} == {s, t}]
    rest = [e for e in edges if {e[0], e[1]} != {s, t}]
    f = _uf_components(inner, [e for e in rest if e[0] in inner and e[1] in inner])
    groups = {}
    for e in rest:
        v = e[0] if e[0] in inner else e[1]
        if v not in inner:
            return None  # self-loop at a terminal
        groups.setdefault(f(v), []).append(e)
    branches = [[e] for e in direct] + list(groups.values())
    if len(branches) >= 2:
        ch = [sp_tree(b, s, t) for b in branches]
        return None if any(c is None for c in ch) else ('P', ch)
    # single branch: series split at cut vertices separating s and t
    adj = {v: [] for v in verts}
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)

    def reach(removed):
        seen, st = {s}, [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if w != removed and w not in seen:
                    seen.add(w)
                    st.append(w)
        return seen
    cuts = [v for v in inner if t not in reach(v)]
    if not cuts:
        return None
    # order cut vertices by distance from s
    dist, st = {s: 0}, [s]
    i = 0
    order = [s]
    while i < len(order):
        v = order[i]
        i += 1
        for w in adj[v]:
            if w not in dist:
                dist[w] = dist[v] + 1
                order.append(w)
    chain = [s] + sorted(cuts, key=lambda v: dist[v]) + [t]
    cutset = set(chain)
    g = _uf_components(verts - cutset, [e for e in edges if e[0] not in cutset and e[1] not in cutset])
    attach = {}
    for e in edges:
        for x, y in (e, e[::-1]):
            if x not in cutset and y in cutset:
                attach.setdefault(g(x), set()).add(y)
    pos = {v: k for k, v in enumerate(chain)}
    segs = {k: [] for k in range(len(chain) - 1)}
    for e in edges:
        a, b = e
        if a in cutset and b in cutset:
            ka, kb = sorted((pos[a], pos[b]))
            if kb != ka + 1:
                return None
            segs[ka].append(e)
        else:
            x = a if a not in cutset else b
            att = sorted(pos[v] for v in attach.get(g(x), ()))
            if len(att) != 2 or att[1] != att[0] + 1:
                return None
            segs[att[0]].append(e)
    ch = []
    for k in range(len(chain) - 1):
        if not segs[k]:
            return None
        c = sp_tree(segs[k], chain[k], chain[k + 1])
        if c is None:
            return None
        ch.append(c)
    return ('S', ch)


def kh(tree, rng=None):
    """(k, h) of def:spindex, binary folding of each S/P node in random order if rng."""
    if tree[0] == 'e':
        return (0, 0)
    ch = [kh(c, rng) for c in tree[1]]
    if rng is not None:
        rng.shuffle(ch)
    k, h = ch[0]
    for k2, h2 in ch[1:]:
        if tree[0] == 'S':
            k, h = k + k2 + (1 if (h % 2 == 1 and h2 % 2 == 1) else 0), h + h2
        else:
            k, h = k + k2 + (1 if (h % 2 == 0 and h2 % 2 == 0) else 0), h + h2 + 1
    return k, h


def k_over_decompositions(nv, edges, rng, reps=6):
    """set of (k,h) over every terminal pair (s,t) with G = N1 || N2 and `reps` random foldings."""
    out = {}
    for s in range(nv):
        for t in range(s + 1, nv):
            tr = sp_tree(list(edges), s, t)
            if tr is None or tr[0] != 'P':
                continue
            vals = {kh(tr, None)} | {kh(tr, rng) for _ in range(reps)}
            out[(s, t)] = vals
    return out


# ------------------------------------------------------------------ exact Gamma at half-integers, Beta reduction
def gamma_half(x):
    """Gamma(x), x in 1/2 Z_{>0}: returns (Fraction r, p) with Gamma(x) = r * pi^{p/2}."""
    x = Fr(x)
    assert x > 0 and (2 * x).denominator == 1, x
    if x.denominator == 1:
        return (Fr(math.factorial(int(x) - 1)), 0)
    n = int(x - Fr(1, 2))
    return (Fr(math.factorial(2 * n), 4 ** n * math.factorial(n)), 1)


def _gmul(a, b, inv=False):
    if inv:
        return (a[0] / b[0], a[1] - b[1])
    return (a[0] * b[0], a[1] + b[1])


def sp_value(nv, edges, alpha, q, rng=None):
    """exact I_q(G;alpha) by series/parallel Beta reduction; returns (r, p, minarg, nsteps): I = r pi^{p/2}.
    Raises ValueError if a Gamma argument is <= 0 or the graph does not reduce to a bigon."""
    q = Fr(q)
    E = [[a, b, Fr(al)] for (a, b), al in zip(edges, alpha)]
    val = (Fr(1), 0)
    minarg = None

    def G(x):
        nonlocal minarg
        minarg = x if minarg is None else min(minarg, x)
        if x <= 0:
            raise ValueError("Gamma argument %s" % x)
        return gamma_half(x)
    steps = 0
    while True:
        verts = set(v for e in E for v in e[:2])
        if len(E) == 2 and len(verts) == 2:
            a1, a2 = E[0][2], E[1][2]
            if a1 + a2 != q:
                raise ValueError("bigon exponents %s+%s != q" % (a1, a2))
            val = _gmul(_gmul(val, _gmul(G(a1), G(a2))), G(q), inv=True)
            return val[0], val[1], minarg, steps
        cand = []
        for i in range(len(E)):
            for j in range(i + 1, len(E)):
                if {E[i][0], E[i][1]} == {E[j][0], E[j][1]}:
                    cand.append(('P', i, j))
        deg = {}
        for k, e in enumerate(E):
            for v in e[:2]:
                deg.setdefault(v, []).append(k)
        for v, inc in deg.items():
            if len(inc) == 2:
                i, j = inc
                ui = E[i][0] if E[i][1] == v else E[i][1]
                uj = E[j][0] if E[j][1] == v else E[j][1]
                if ui != uj:
                    cand.append(('S', i, j, v))
        if not cand:
            raise ValueError("not series-parallel")
        c = cand[rng.randrange(len(cand))] if rng is not None else cand[0]
        steps += 1
        i, j = c[1], c[2]
        a1, a2 = E[i][2], E[j][2]
        if c[0] == 'P':
            val = _gmul(_gmul(val, _gmul(G(q - a1), G(q - a2))), G(2 * q - a1 - a2), inv=True)
            new = [E[i][0], E[i][1], a1 + a2 - q]
        else:
            v = c[3]
            ui = E[i][0] if E[i][1] == v else E[i][1]
            uj = E[j][0] if E[j][1] == v else E[j][1]
            val = _gmul(_gmul(val, _gmul(G(a1), G(a2))), G(a1 + a2), inv=True)
            new = [ui, uj, a1 + a2]
        E = [e for k, e in enumerate(E) if k not in (i, j)] + [new]


def sp_value_mp(nv, edges, alpha, q):
    """same reduction (first available step) with mpmath Gamma for arbitrary real exponents."""
    import mpmath as mp
    q = mp.mpf(q)
    E = [[a, b, mp.mpf(al)] for (a, b), al in zip(edges, alpha)]
    val = mp.mpf(1)
    while True:
        verts = set(v for e in E for v in e[:2])
        if len(E) == 2 and len(verts) == 2:
            return val * mp.gamma(E[0][2]) * mp.gamma(E[1][2]) / mp.gamma(q)
        done = False
        for i in range(len(E)):
            for j in range(i + 1, len(E)):
                if not done and {E[i][0], E[i][1]} == {E[j][0], E[j][1]}:
                    a1, a2 = E[i][2], E[j][2]
                    val *= mp.gamma(q - a1) * mp.gamma(q - a2) / mp.gamma(2 * q - a1 - a2)
                    new = [E[i][0], E[i][1], a1 + a2 - q]
                    E = [e for k, e in enumerate(E) if k not in (i, j)] + [new]
                    done = True
        if done:
            continue
        deg = {}
        for k, e in enumerate(E):
            for v in e[:2]:
                deg.setdefault(v, []).append(k)
        for v, inc in deg.items():
            if len(inc) == 2:
                i, j = inc
                ui = E[i][0] if E[i][1] == v else E[i][1]
                uj = E[j][0] if E[j][1] == v else E[j][1]
                if ui != uj:
                    a1, a2 = E[i][2], E[j][2]
                    val *= mp.gamma(a1) * mp.gamma(a2) / mp.gamma(a1 + a2)
                    E = [e for k, e in enumerate(E) if k not in (i, j)] + [[ui, uj, a1 + a2]]
                    done = True
                    break
        if not done:
            raise ValueError("not series-parallel")


def convergent(nv, edges, alpha, q):
    N = len(edges)
    for r in range(1, N):
        for S in itertools.combinations(range(N), r):
            if sum(alpha[e] for e in S) <= q * loops_of(nv, edges, S):
                return False
    return True


def compositions(total, parts):
    if parts == 1:
        if total >= 1:
            yield (total,)
        return
    for a in range(1, total - parts + 2):
        for rest in compositions(total - a, parts - 1):
            yield (a,) + rest


# ------------------------------------------------------------------ Hepp sectors
def all_perms(N):
    return np.array(list(itertools.permutations(range(N))), dtype=np.int64)


def sector_loops(nv, edges, perms):
    """l(A_k), A_k = first k edges of the sector, k = 1..N-1 -> array (S, N-1)."""
    S, N = perms.shape
    out = np.zeros((S, N - 1), dtype=np.int64)
    for s in range(S):
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        lp = 0
        for k in range(N - 1):
            a, b = edges[perms[s, k]]
            ra, rb = f(a), f(b)
            if ra == rb:
                lp += 1
            else:
                par[ra] = rb
            out[s, k] = lp
    return out


# ------------------------------------------------------------------ periods: sector Gauss-Jacobi
@njit(parallel=True, cache=False)
def _period_sum(X, W, E, q):
    S, d, m = X.shape
    nmon = E.shape[1]
    out = np.zeros(S)
    for s in prange(S):
        maxp = 0
        for k in range(nmon):
            for j in range(d):
                if E[s, k, j] > maxp:
                    maxp = E[s, k, j]
        Pw = np.ones((d, m, maxp + 1))
        for j in range(d):
            for i in range(m):
                for p in range(1, maxp + 1):
                    Pw[j, i, p] = Pw[j, i, p - 1] * X[s, j, i]
        idx = np.zeros(d, dtype=np.int64)
        npts = m ** d
        tot = 0.0
        for g in range(npts):
            r = g
            w = 1.0
            for j in range(d):
                idx[j] = r % m
                r //= m
                w *= W[s, j, idx[j]]
            Ut = 0.0
            for k in range(nmon):
                v = 1.0
                for j in range(d):
                    v *= Pw[j, idx[j], E[s, k, j]]
                Ut += v
            tot += w * Ut ** (-q)
        out[s] = tot
    return out


_GJ = {}


def gj01(m, beta):
    """nodes/weights for int_0^1 x^{beta-1} f(x) dx."""
    key = (m, float(beta))
    if key not in _GJ:
        s, w = roots_jacobi(m, 0.0, float(beta) - 1.0)
        _GJ[key] = ((1.0 + s) / 2.0, w * 2.0 ** (-float(beta)))
    return _GJ[key]


def period_sector_gj(nv, edges, alpha, q, m, perms=None):
    """int_{RP^{N-1}_{>0}} prod t^{alpha-1} U^{-q} iota_E vol by Hepp sectors + Gauss-Jacobi (m nodes per axis)."""
    N = len(edges)
    if perms is None:
        perms = all_perms(N)
    comps = kirchhoff_complements(nv, edges)
    Mem = np.zeros((len(comps), N), dtype=np.int64)
    for k, c in enumerate(comps):
        for e in c:
            Mem[k, e] = 1
    ell = sector_loops(nv, edges, perms)
    al = np.array([float(a) for a in alpha])
    acum = np.cumsum(al[perms], axis=1)[:, :N - 1]
    beta = acum - float(q) * ell
    if beta.min() <= 0:
        raise ValueError("divergent sector, min beta %g" % beta.min())
    memc = np.cumsum(Mem[:, perms], axis=2)            # (nmon, S, N)
    E = np.transpose(memc[:, :, :N - 1], (1, 0, 2)) - ell[:, None, :]
    assert E.min() >= 0
    zero_rows = (E.sum(axis=2) == 0).sum(axis=1)
    assert np.all(zero_rows == 1), "leading monomial not unique"
    S = perms.shape[0]
    X = np.zeros((S, N - 1, m))
    W = np.zeros((S, N - 1, m))
    for s in range(S):
        for j in range(N - 1):
            X[s, j], W[s, j] = gj01(m, beta[s, j])
    return float(_period_sum(X, W, E.astype(np.int64), float(q)).sum())


# ------------------------------------------------------------------ kernel density (numba)
@njit(cache=False)
def _det(A, k):
    if k == 0:
        return 1.0
    B = A[:k, :k].copy()
    d = 1.0
    for c in range(k):
        p = c
        mx = abs(B[c, c])
        for r in range(c + 1, k):
            if abs(B[r, c]) > mx:
                mx = abs(B[r, c])
                p = r
        if mx == 0.0:
            return 0.0
        if p != c:
            for j in range(k):
                tmp = B[c, j]
                B[c, j] = B[p, j]
                B[p, j] = tmp
            d = -d
        d *= B[c, c]
        for r in range(c + 1, k):
            f = B[r, c] / B[c, c]
            if f != 0.0:
                for j in range(c, k):
                    B[r, j] -= f * B[c, j]
    return d


@njit(cache=False)
def _density_at(lt, drop, N, n, H, T, C, comp, Y, Q, pidx, pcoef, pcomp, npairs, ins, ext_a0, ext_a, ext_p,
                y, wT, A, keep):
    """D(t) * t_drop  (log t given), with Omega = D iota_E vol; returns (value_without_U_power, logU, pU)."""
    nT = comp.shape[0]
    mx = -1e300
    for k in range(nT):
        s = 0.0
        for e in range(N):
            if comp[k, e]:
                s += lt[e]
        wT[k] = s
        if s > mx:
            mx = s
    ssum = 0.0
    for k in range(nT):
        wT[k] = math.exp(wT[k] - mx)
        ssum += wT[k]
    logU = mx + math.log(ssum)
    for e in range(N):
        for i in range(H):
            acc = 0.0
            for k in range(nT):
                acc += wT[k] * Y[k, e, i]
            y[e, i] = acc / ssum
    c = 0
    for e in range(N):
        if e != drop:
            keep[c] = e
            c += 1
    if T == 0:
        for i in range(H):
            for r in range(n):
                for cc in range(N - 1):
                    e = keep[cc]
                    A[i * n + r, cc] = C[r, e] * y[e, i]
        core = _det(A, n * H)
        pU = float(H)
    else:
        core = 0.0
        for k in range(npairs[drop]):
            s1 = pidx[drop, k, 0]
            s2 = pidx[drop, k, 1]
            poly = 0.0
            for g in range(N):
                poly += Q[s1, s2, g] * math.exp(lt[g])
            for i in range(H):
                for r in range(n):
                    for cc in range(N - 3):
                        e = pcomp[drop, k, cc]
                        A[i * n + r, cc] = C[r, e] * y[e, i]
            core += pcoef[drop, k] * poly * _det(A, n * H)
        pU = H + 1.5
    if drop % 2 == 1:
        core = -core
    for q in range(ins.shape[0]):
        core *= y[ins[q, 0], ins[q, 1]]
    for q in range(ext_a0.shape[0]):
        lin = ext_a0[q]
        for e in range(N):
            for i in range(H):
                lin += ext_a[q, e, i] * y[e, i]
        core *= lin ** ext_p[q]
    return core, logU, pU


@njit(parallel=True, cache=False)
def _kernel_sum(perms, unodes, uweights, usq, N, n, H, T, C, comp, Y, Q, pidx, pcoef, pcomp, npairs, ins,
                ext_a0, ext_a, ext_p):
    S = perms.shape[0]
    d = N - 1
    m = unodes.shape[0]
    out = np.zeros(S)
    nT = comp.shape[0]
    for s in prange(S):
        drop = perms[s, N - 1]
        lt = np.zeros(N)
        lx = np.zeros(d)
        y = np.zeros((N, max(H, 1)))
        wT = np.zeros(nT)
        A = np.zeros((max(n * H, 1), N))
        keep = np.zeros(N, dtype=np.int64)
        npts = m ** d
        tot = 0.0
        for g in range(npts):
            r = g
            w = 1.0
            logjac = 0.0
            for j in range(d):
                ij = r % m
                r //= m
                u = unodes[ij]
                w *= uweights[ij]
                if usq:
                    lx[j] = 2.0 * math.log(u)
                    w *= 2.0 * u
                else:
                    lx[j] = math.log(u)
                logjac += j * lx[j]
            acc = 0.0
            lt[perms[s, N - 1]] = 0.0
            for k in range(N - 2, -1, -1):
                acc += lx[k]
                lt[perms[s, k]] = acc
            core, logU, pU = _density_at(lt, drop, N, n, H, T, C, comp, Y, Q, pidx, pcoef, pcomp, npairs, ins,
                                         ext_a0, ext_a, ext_p, y, wT, A, keep)
            tot += w * core * math.exp(logjac - pU * logU)
        out[s] = tot
    return out


@njit(cache=False)
def _density_points(LT, drops, N, n, H, T, C, comp, Y, Q, pidx, pcoef, pcomp, npairs, ins, ext_a0, ext_a, ext_p):
    P = LT.shape[0]
    out = np.zeros(P)
    nT = comp.shape[0]
    y = np.zeros((N, max(H, 1)))
    wT = np.zeros(nT)
    A = np.zeros((max(n * H, 1), N))
    keep = np.zeros(N, dtype=np.int64)
    for p in range(P):
        core, logU, pU = _density_at(LT[p], drops[p], N, n, H, T, C, comp, Y, Q, pidx, pcoef, pcomp, npairs, ins,
                                     ext_a0, ext_a, ext_p, y, wT, A, keep)
        out[p] = core * math.exp(-pU * logU - LT[p, drops[p]])
    return out


def gl01(m):
    s, w = roots_legendre(m)
    return (1.0 + s) / 2.0, w / 2.0


class Kernel:
    """K_Gamma(lambda; m) * prod extra factors, Definition def:kernel, kappa = 0, T in {0,1} (T=1: n = 2).
    lam: list over non-root vertices (root nv-1) of H-tuples; ins: list of (e, i) (repeat for powers);
    extra: list of (a0, {(e,i): a}, p): factor (a0 + sum a y^i_e)^p (a polynomial in the currents)."""

    def __init__(self, nv, edges, H, T, lam, ins=(), extra=(), C=None):
        G = L.Graph(nv, edges)
        self.G = G
        self.N, self.n, self.H, self.T = G.N, G.n, H, T
        N, n = self.N, self.n
        assert N - 1 == n * (H + T), "not of degree N-1"
        Bm = G.incidence()
        Cm = G.cycle_matrix() if C is None else C
        if n:
            assert L.det_int(L.transpose(Bm) + Cm) > 0
        self.Cint = Cm
        self.C = np.array(Cm, dtype=float).reshape(n, N)
        trees = G.spanning_trees()
        self.comp = np.zeros((len(trees), N), dtype=np.int64)
        self.Y = np.zeros((len(trees), N, max(H, 1)))
        for k, Tr in enumerate(trees):
            for e in range(N):
                if e not in Tr:
                    self.comp[k, e] = 1
            if H:
                BT = [[Fr(Bm[e][a]) for a in range(G.nv - 1)] for e in Tr]
                Bi = L.inv(L.transpose(BT))
                for i in range(H):
                    yT = [sum(Bi[a][b] * Fr(lam[b][i]) for b in range(G.nv - 1)) for a in range(G.nv - 1)]
                    for j, e in enumerate(Tr):
                        self.Y[k, e, i] = float(yT[j])
        self.Q = np.zeros((N, N, N))
        self.pidx = np.zeros((N, max(1, math.comb(N - 1, 2)), 2), dtype=np.int64)
        self.pcoef = np.zeros((N, max(1, math.comb(N - 1, 2))))
        self.pcomp = np.zeros((N, max(1, math.comb(N - 1, 2)), max(N - 3, 1)), dtype=np.int64)
        self.npairs = np.zeros(N, dtype=np.int64)
        if T == 1:
            assert n == 2
            # adj(M)_{rs} = sum_g a_{rs,g} t_g
            a = np.zeros((2, 2, N))
            for g in range(N):
                a[0, 0, g] = Cm[1][g] ** 2
                a[1, 1, g] = Cm[0][g] ** 2
                a[0, 1, g] = a[1, 0, g] = -Cm[0][g] * Cm[1][g]
            self.Q = np.einsum('re,rsg,sf->efg', self.C, a, self.C)
            for drop in range(N):
                keep = [e for e in range(N) if e != drop]
                k = 0
                for p1, p2 in itertools.combinations(range(N - 1), 2):
                    s1, s2 = keep[p1], keep[p2]
                    dC = Cm[0][s1] * Cm[1][s2] - Cm[0][s2] * Cm[1][s1]
                    if dC == 0:
                        continue
                    sgn = (-1) ** (p1 + p2 - 1)
                    self.pidx[drop, k] = (s1, s2)
                    self.pcoef[drop, k] = sgn * (-0.5) * dC
                    rest = [keep[p] for p in range(N - 1) if p not in (p1, p2)]
                    if rest:
                        self.pcomp[drop, k, :len(rest)] = rest
                    k += 1
                self.npairs[drop] = k
        self.ins = np.array(list(ins), dtype=np.int64).reshape(-1, 2)
        self.ext_a0 = np.array([float(x[0]) for x in extra])
        self.ext_a = np.zeros((len(extra), N, max(H, 1)))
        for q, x in enumerate(extra):
            for (e, i), v in x[1].items():
                self.ext_a[q, e, i] = float(v)
        self.ext_p = np.array([int(x[2]) for x in extra], dtype=np.int64)

    def _args(self):
        return (self.N, self.n, self.H, self.T, self.C, self.comp, self.Y, self.Q, self.pidx, self.pcoef,
                self.pcomp, self.npairs, self.ins, self.ext_a0, self.ext_a, self.ext_p)

    def density(self, t, drop=None):
        """D(t) (Omega = D iota_E vol) at the float point t, using the coefficient of wedge_{f != drop} dt_f."""
        t = np.asarray(t, dtype=float)
        drop = self.N - 1 if drop is None else drop
        LT = np.log(t)[None, :]
        return float(_density_points(LT, np.array([drop], dtype=np.int64), *self._args())[0])

    def integrate(self, m, usq=None, perms=None):
        if self.N == 1:
            return self.density([1.0], 0)
        usq = (self.T == 1) if usq is None else usq
        if perms is None:
            perms = all_perms(self.N)
        u, w = gl01(m)
        return float(_kernel_sum(perms, u, w, bool(usq), *self._args()).sum())


# ------------------------------------------------------------------ exact numerator (sympy), T=1, H=0, n even
def exact_numerators_T1H0(nv, edges):
    """H=0, T=1, n even: D(t) = (-1)^drop Num_drop(t) U^{-1/2-n/2} on the chart t_drop = 1 (any t); Num_drop is
    (-1/2)^{n/2} det C[:,keep] Hf((C^T adj(M) C)[keep,keep]) as an exact sympy polynomial."""
    import sympy as sp
    G = L.Graph(nv, edges)
    N, n = G.N, G.n
    assert n % 2 == 0 and N - 1 == n
    Cm = G.cycle_matrix()
    ts = sp.symbols('t0:%d' % N, positive=True)
    Cs = sp.Matrix(Cm)
    M = Cs * sp.diag(*ts) * Cs.T
    adj = M.adjugate()
    P = (Cs.T * adj * Cs).applyfunc(sp.expand)

    def hafnian(idx):
        if not idx:
            return sp.Integer(1)
        a = idx[0]
        tot = 0
        for j in range(1, len(idx)):
            b = idx[j]
            rest = idx[1:j] + idx[j + 1:]
            tot += P[a, b] * hafnian(rest)
        return tot
    out = []
    for drop in range(N):
        keep = [e for e in range(N) if e != drop]
        dC = sp.Matrix(Cm)[:, keep].det()
        num = sp.expand(sp.Rational(-1, 2) ** (n // 2) * dC * hafnian(keep))
        poly = sp.Poly(num, *ts)
        mons = np.array([m for m, _ in poly.terms()], dtype=np.int64).reshape(-1, N)
        coefs = np.array([float(c) for _, c in poly.terms()])
        out.append((mons, coefs))
    comps = G.kirchhoff_monomials()
    Mem = np.zeros((len(comps), N), dtype=np.int64)
    for k, c in enumerate(comps):
        for e in c:
            Mem[k, e] = 1
    return out, Mem, n


def integrate_exact_T1H0(nv, edges, m, data=None):
    """sector GL (x = u^2) of the exact-numerator density of exact_numerators_T1H0."""
    nums, Mem, n = data if data is not None else exact_numerators_T1H0(nv, edges)
    N = len(edges)
    perms = all_perms(N)
    u, w = gl01(m)
    d = N - 1
    grid = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int64)
    U_ = u[grid]
    Wt = np.prod(w[grid] * 2 * U_, axis=1)
    LX = 2 * np.log(U_)
    logjac = LX @ np.arange(d)
    tot = 0.0
    for perm in perms:
        drop = perm[-1]
        LT = np.zeros((len(grid), N))
        acc = np.zeros(len(grid))
        for k in range(N - 2, -1, -1):
            acc = acc + LX[:, k]
            LT[:, perm[k]] = acc
        lw = LT @ Mem.T
        mx = lw.max(axis=1)
        logU = mx + np.log(np.exp(lw - mx[:, None]).sum(axis=1))
        mons, coefs = nums[drop]
        num = (np.exp(LT @ mons.T) * coefs).sum(axis=1)
        sg = -1.0 if drop % 2 else 1.0
        tot += float(np.sum(Wt * sg * num * np.exp(logjac - (0.5 + n / 2) * logU)))
    return tot
