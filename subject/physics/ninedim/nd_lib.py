"""nd_lib: first-principles superfield Feynman rules for Map(C^H x R_dR, Bg), (H,T) = (H,1), H even.

Conventions (NINEDIM.md Sec. 2):
  theta^0 = dtau, theta^i = dzbar^i (i = 1..H), odd;  A(x,theta) = sum_S A_S(x) theta^S, total parity odd.
  int_X Omega ^ F := v_H int d^{2H+1}x B[F],  B[F] = coefficient of theta^0 ... theta^H (theta's on the right),
  v_H = 2^H (sign immaterial: enters the theta/tree ratio as v_H^{-2}).
  heat kernel   K_t(x,th; y,th') = c0 k_t(x-y) prod_{a=0..H} (th^a - th'^a),  k_t = (4 pi t)^{-(2H+1)/2} e^{-|x|^2/4t},
  propagator    P(x,th; y,th') = c0 int dt/t k_t(x-y) sum_a (-1)^a E^a prod_{b != a} (th^b - th'^b),
                E^0 = (tau-tau')/2, E^i = zbar^i - zbar'^i  (P = int dt D*_x K_t, D* = -(i_tau d_tau + 4 sum i_zbar d_z)),
  c0 = 1/v_H (times kappa^{-1}); overall signs of c0, P cancel in the theta/tree ratio (K once on each side, P ten times).
  super-Wick: contraction of superfields i < j in a product of odd superfields: (-1)^{i+j-3} <A_i A_j> (rest),
  <A_i A_j> = kernel(x_i, th_i; x_j, th_j); the odd K is contracted first and stays in front.
Exact rationals (Fraction) or python ints throughout.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations
import math


# ----------------------------------------------------------------------------- small exact linear algebra
def det(M):
    n = len(M)
    if n == 0:
        return Fr(1)
    A = [[Fr(x) for x in r] for r in M]
    d = Fr(1)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i] != 0), None)
        if p is None:
            return Fr(0)
        if p != i:
            A[i], A[p] = A[p], A[i]
            d = -d
        d *= A[i][i]
        for r in range(i + 1, n):
            if A[r][i] != 0:
                f = A[r][i] / A[i][i]
                for c in range(i, n):
                    A[r][c] -= f * A[i][c]
    return d


def inv(M):
    n = len(M)
    A = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for i in range(n):
        p = next(r for r in range(i, n) if A[r][i] != 0)
        A[i], A[p] = A[p], A[i]
        piv = A[i][i]
        A[i] = [x / piv for x in A[i]]
        for r in range(n):
            if r != i and A[r][i] != 0:
                f = A[r][i]
                A[r] = [x - f * y for x, y in zip(A[r], A[i])]
    return [r[n:] for r in A]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


def parity(seq):
    s = list(seq)
    return sum(1 for i in range(len(s)) for j in range(i + 1, len(s)) if s[i] > s[j]) % 2


def perm_sign(seq):
    return -1 if parity(seq) else 1


# ----------------------------------------------------------------------------- graphs
def theta_graph(l):
    """htk labelling: w = 0, interior vertices numbered along paths A, B, C, root u = V-1; edges in path order."""
    V = sum(l) - 1
    edges, interior, nxt = [], [], 1
    for n_ in l:
        prev, ints = 0, []
        for j in range(n_):
            if j == n_ - 1:
                cur = V - 1
            else:
                cur = nxt
                nxt += 1
                ints.append(cur)
            edges.append((prev, cur))
            prev = cur
        interior.append(ints)
    return V, edges, interior


def cycle_matrix(V, edges, interior):
    """rows: P_A - P_C, P_B - P_C (path indicators, orientation w -> u), first row sign-fixed so det[B^T; C] > 0."""
    N = len(edges)
    lens = [len(x) + 1 for x in interior]
    ind = []
    s = 0
    for L in lens:
        ind.append([1 if s <= e < s + L else 0 for e in range(N)])
        s += L
    C = [[ind[0][e] - ind[2][e] for e in range(N)], [ind[1][e] - ind[2][e] for e in range(N)]]
    BT = [[(1 if edges[e][0] == v else 0) - (1 if edges[e][1] == v else 0) for e in range(N)] for v in range(V - 1)]
    d = det(BT + C)
    assert d != 0
    if d < 0:
        C[0] = [-x for x in C[0]]
    return C


# ----------------------------------------------------------------------------- Gaussian data
class Network:
    """edge times t (Fractions), sources lam[v] in Q^H for v < V-1 (root gets -sum).  Root of the Gaussian = V-1."""

    def __init__(self, V, edges, t, lam, H):
        self.V, self.edges, self.t, self.H = V, edges, [Fr(x) for x in t], H
        N = len(edges)
        self.N = N
        B = [[(1 if edges[e][0] == v else 0) - (1 if edges[e][1] == v else 0) for v in range(V - 1)] for e in range(N)]
        self.B = B
        Lam = [[sum(Fr(B[e][a] * B[e][b]) / self.t[e] for e in range(N)) for b in range(V - 1)] for a in range(V - 1)]
        self.Lam = Lam
        Li = inv(Lam)
        self.Li = Li
        BLi = matmul(B, Li)
        self.G = matmul(BLi, transpose(B))                    # (B Lambda^{-1} B^T)_{ef}
        self.cov_tau = [[2 * self.G[e][f] for f in range(N)] for e in range(N)]   # <tau_e tau_f>
        # currents y^i = t^{-1} B Lambda^{-1} lam^i ; zbar means <zbar_e^i> = 4 t_e y^i_e
        self.y = []
        for i in range(H):
            li = [Fr(lam[v][i]) for v in range(V - 1)]
            phi = [sum(Li[a][b] * li[b] for b in range(V - 1)) for a in range(V - 1)]
            self.y.append([sum(B[e][a] * phi[a] for a in range(V - 1)) / self.t[e] for e in range(N)])
        self.zbar = [[4 * self.t[e] * self.y[i][e] for e in range(N)] for i in range(H)]
        self.detLam = det(Lam)
        self.U = self.detLam * math.prod(self.t)


# ----------------------------------------------------------------------------- htk density (Definitions def:cycles..def:kernel, T = 1, n = 2)
def htk_top_coef(net, C, e_star):
    """coefficient of dt_{I minus e*} (increasing order) in A_12 ^ prod_{i,r} psi^i_r  (= U^{H+1/2} Omega_Gamma);
    Omega_Gamma = D(t) iota_E dt^N  =>  t_{e*} D(t) U^{H+1/2} = (-1)^{e*} * this."""
    N, H, t = net.N, net.H, net.t
    M = [[sum(C[r][e] * t[e] * C[s][e] for e in range(N)) for s in range(2)] for r in range(2)]
    Mi = inv(M)
    K = [[sum(C[r][e] * Mi[r][s] * C[s][f] for r in range(2) for s in range(2)) for f in range(N)] for e in range(N)]
    a = {}
    for e in range(N):
        for f in range(e + 1, N):
            a[(e, f)] = -Fr(1, 2) * K[e][f] * (C[0][e] * C[1][f] - C[0][f] * C[1][e])
    psi = []
    for i in range(H):
        for r in range(2):
            psi.append([C[r][e] * net.y[i][e] for e in range(N)])
    J = [e for e in range(N) if e != e_star]
    tot = Fr(0)
    for e, f in combinations(J, 2):
        if a[(e, f)] == 0:
            continue
        rest = [j for j in J if j not in (e, f)]
        sg = perm_sign([J.index(e), J.index(f)] + [J.index(j) for j in rest])
        tot += a[(e, f)] * sg * det([[psi[k][j] for j in rest] for k in range(len(psi))])
    return tot


# ----------------------------------------------------------------------------- Berezin part
def edge_row(V, e):
    r = [0] * V
    r[e[0]] += 1
    r[e[1]] -= 1
    return r


def pair_dets(V, edges, e_star, r_top):
    """det of the V x V direction block for each omitted pair {f, g} of propagator edges:
    rows = [K edge, propagator edges (edge order) minus the pair, top row at r_top], columns = vertices 0..V-1."""
    P = [e for e in range(len(edges)) if e != e_star]
    out = {}
    for f, g in combinations(P, 2):
        rows = [edge_row(V, edges[e_star])] + [edge_row(V, edges[e]) for e in P if e not in (f, g)]
        top = [0] * V
        top[r_top] = 1
        rows.append(top)
        out[(f, g)] = int(det(rows))
    return out


def direction_sequences(nP, D):
    """all sequences a in {0..D-1}^nP with each direction exactly twice (nP = 2D); yields (a, inv parity)."""
    assert nP == 2 * D
    def rec(prefix, counts):
        if len(prefix) == nP:
            yield tuple(prefix)
            return
        for d in range(D):
            if counts[d] < 2:
                counts[d] += 1
                prefix.append(d)
                yield from rec(prefix, counts)
                prefix.pop()
                counts[d] -= 1
    for a in rec([], [0] * D):
        yield a, parity(a)


_SEQ_CACHE = {}


def seq_table(nP, D):
    key = (nP, D)
    if key not in _SEQ_CACHE:
        rows = []
        for a, p in direction_sequences(nP, D):
            pairs = []
            for d in range(D):
                idx = [k for k in range(nP) if a[k] == d]
                pairs.append(tuple(idx))
            rows.append((a, p, pairs))
        _SEQ_CACHE[key] = rows
    return _SEQ_CACHE[key]


def s_col(V, D):
    """sign of the column permutation vertex-major -> direction-major (transpose of a V x D grid)."""
    return -1 if (math.comb(V, 2) * math.comb(D, 2)) % 2 else 1


def berezin_full(V, D, edges, e_star, r_top, a):
    """direct B_0..B_{V-1} of K * prod_P (omitting a_f) * theta_r^top for one direction sequence a:
    determinant of the (DV) x (DV) matrix (rows: linear forms in product order, columns: vertex-major), times
    prod_f (-1)^{a_f} (interior-product signs).  Validation of the factorized sign."""
    P = [e for e in range(len(edges)) if e != e_star]
    rows = []
    def form(e, d):
        r = [0] * (D * V)
        r[D * edges[e][0] + d] += 1
        r[D * edges[e][1] + d] -= 1
        return r
    for d in range(D):
        rows.append(form(e_star, d))
    sg = 1
    for k, e in enumerate(P):
        sg *= (-1) ** a[k]
        for d in range(D):
            if d != a[k]:
                rows.append(form(e, d))
    for d in range(D):
        r = [0] * (D * V)
        r[D * r_top + d] = 1
        rows.append(r)
    return sg * int(det(rows))


def pattern_sum(net, edges, e_star, r_top):
    """S = sum over direction sequences of [Berezin coefficient] * [Gaussian moment of prod_f E^{a_f}_f].
    Berezin coefficient = s_col * (-1)^{inv(a)} * prod_d det(pair_d)   (validated against berezin_full).
    Moments: direction 0: <E^0_f E^0_g> = <tau_f tau_g>/4; direction i: <zbar^i_f><zbar^i_g> (holomorphic means).
    Exact: tables scaled to integers, summed as python ints (numpy object arrays)."""
    import numpy as np
    V, H = net.V, net.H
    D = H + 1
    P = [e for e in range(len(edges)) if e != e_star]
    nP = len(P)
    pdet = pair_dets(V, edges, e_star, r_top)
    pairs_all = list(combinations(range(nP), 2))
    pidx = {pq: k for k, pq in enumerate(pairs_all)}
    scale = Fr(1)
    tables = []
    for d in range(D):
        vals = []
        for k, l in pairs_all:
            f, g = P[k], P[l]
            dd = pdet[(f, g)]
            if dd == 0:
                vals.append(Fr(0))
                continue
            m = net.cov_tau[f][g] / 4 if d == 0 else net.zbar[d - 1][f] * net.zbar[d - 1][g]
            vals.append(dd * m)
        den = math.lcm(*[v.denominator for v in vals])
        scale /= den
        tables.append(np.array([int(v * den) for v in vals], dtype=object))
    key = (nP, D)
    if key not in _IDX_CACHE:
        rows = seq_table(nP, D)
        idx = np.array([[pidx[pairs[d]] for d in range(D)] for a, p, pairs in rows], dtype=np.int64)
        sgn = np.array([-1 if p else 1 for a, p, pairs in rows], dtype=object)
        _IDX_CACHE[key] = (idx, sgn)
    idx, sgn = _IDX_CACHE[key]
    prod = sgn.copy()
    for d in range(D):
        prod = prod * tables[d][idx[:, d]]
    return s_col(V, D) * Fr(int(prod.sum())) * scale


_IDX_CACHE = {}


def face_ratio(net, edges, C, e_star, r_top):
    """R~ = (4 pi)^{2H+1} * Phi'_{e*} / (t_{e*} D(t)), Phi' = (4pi)^{-(2H+1)} U^{-(2H+1)/2} prod_{f != e*} t_f^{-1} S."""
    S = pattern_sum(net, edges, e_star, r_top)
    coef = htk_top_coef(net, C, e_star)
    tprod = math.prod(net.t[f] for f in range(net.N) if f != e_star)
    if coef == 0:
        return None, S, coef
    return S / tprod * (-1) ** e_star / coef, S, coef
