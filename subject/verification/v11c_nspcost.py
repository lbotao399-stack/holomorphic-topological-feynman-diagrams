"""v11c: s08 prop:nspcost on non-SP graphs (K4 family n=3, prism and K33 n=4), T=0 and T=1.  Own code (vlib, v11_lib).
p = 2^31-1.  f(t) = U^n D_W(t), Omega_Gamma = U^{-H-T/2} W, W = D_W iota_E vol (T=0: W = prod psi^i_r; T=1: W = Pf(A) ^ prod psi),
evaluated mod p (vectorised Gauss with pivoting), random lambda mod p.  Dehomogenised at t_0 = 1; tensor interpolation on
b^{N-1} nodes (degree <= b-1 per variable), validated at 25 random points; full support of p = f prod_m (U y) / U^{k_U};
k_U measured by exact division by U over GF(p) (sympy).  Bounds of eq:nspcost checked on the support.
Run: python3 v11c_nspcost.py"""
import itertools
import math
import os
import random
import sys
import time
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v11_lib as L  # noqa: E402
import vlib  # noqa: E402

P = 2147483647
T0 = time.time()
NFAIL = 0
rng = random.Random(11033)
nrng = np.random.default_rng(11033)


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log(s)


# ------------------------------------------------------------------ mod-p vectorised algebra
def powm(x, e):
    r = np.ones_like(x)
    b = x % P
    while e:
        if e & 1:
            r = r * b % P
        b = b * b % P
        e >>= 1
    return r


def invm(x):
    return powm(x, P - 2)


def det_mod(A):
    A = A.copy() % P
    n_, k, _ = A.shape
    det = np.ones(n_, dtype=np.int64)
    idx = np.arange(n_)
    for c in range(k):
        nzm = A[:, c:, c] != 0
        has = nzm.any(axis=1)
        piv = c + np.argmax(nzm, axis=1)
        det = np.where(has, det, 0)
        rc = A[idx, c, :].copy()
        rp = A[idx, piv, :].copy()
        A[idx, c, :] = rp
        A[idx, piv, :] = rc
        det = np.where(piv != c, (P - det) % P, det)
        pv = np.where(has, A[:, c, c], 1)
        det = det * pv % P
        iv = invm(pv)
        f = A[:, c + 1:, c] * iv[:, None] % P
        A[:, c + 1:, c:] = (A[:, c + 1:, c:] - f[:, :, None] * A[:, None, c, c:] % P) % P
    return det


def solve_mod(A, Bm):
    n_, k, _ = A.shape
    M = np.concatenate([A % P, Bm % P], axis=2)
    idx = np.arange(n_)
    for c in range(k):
        nzm = M[:, c:, c] != 0
        piv = c + np.argmax(nzm, axis=1)
        rc = M[idx, c, :].copy()
        rp = M[idx, piv, :].copy()
        M[idx, c, :] = rp
        M[idx, piv, :] = rc
        iv = invm(np.where(M[:, c, c] != 0, M[:, c, c], 1))
        M[:, c, :] = M[:, c, :] * iv[:, None] % P
        for r in range(k):
            if r != c:
                f = M[:, r, c].copy()
                M[:, r, :] = (M[:, r, :] - f[:, None] * M[:, c, :] % P) % P
    return M[:, :, k:]


def inv_small(Mx):
    """inverse of a small integer matrix mod p (python ints)."""
    k = len(Mx)
    A = [[x % P for x in r] + [1 if i == j else 0 for j in range(k)] for i, r in enumerate(Mx)]
    for c in range(k):
        pr = next(r for r in range(c, k) if A[r][c])
        A[c], A[pr] = A[pr], A[c]
        iv = pow(A[c][c], P - 2, P)
        A[c] = [x * iv % P for x in A[c]]
        for r in range(k):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [(x - f * y) % P for x, y in zip(A[r], A[c])]
    return [r[k:] for r in A]


# ------------------------------------------------------------------ graphs
def k4_sub(lengths):
    base = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    return subdivide(4, base, lengths)


def subdivide(nv, base, lengths):
    edges = []
    for (p, q), ln in zip(base, lengths):
        prev = p
        for _ in range(ln - 1):
            edges.append((prev, nv))
            prev = nv
            nv += 1
        edges.append((prev, q))
    return nv, edges


PRISM = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
K33 = [(a, b) for a in range(3) for b in range(3, 6)]


def chains(nv, edges):
    deg = [0] * nv
    for p, q in edges:
        deg[p] += 1
        deg[q] += 1
    par = list(range(len(edges)))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for v in range(nv):
        if deg[v] == 2:
            inc = [e for e, (p, q) in enumerate(edges) if v in (p, q)]
            par[f(inc[0])] = f(inc[1])
    out = {}
    for e in range(len(edges)):
        out.setdefault(f(e), []).append(e)
    return list(out.values())


def local_admissible(nv, edges, D):
    N = len(edges)
    n = N - nv + 1
    if N != D * n + 1:
        return False
    for r in range(1, N + 1):
        for A in itertools.combinations(range(N), r):
            par = list(range(nv))

            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            rank, vs = 0, set()
            for e in A:
                p, q = edges[e]
                vs |= {p, q}
                a, b = f(p), f(q)
                if a != b:
                    par[a] = b
                    rank += 1
            c = len({f(v) for v in vs})
            if D * (len(A) - rank) > len(A) - c:
                return False
    return True


def matroid_rc(Ccols, S):
    """r*(S), cc*(S) of the vector matroid {C_{.e}}_{e in S} (fundamental-circuit graph)."""
    S = list(S)
    if not S:
        return 0, 0
    basis, rows = [], []
    for e in S:
        if L.rank_int(rows + [Ccols[e]]) > len(rows):
            rows.append(Ccols[e])
            basis.append(e)
    r = len(basis)
    par = {e: e for e in S}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for x in S:
        if x in basis:
            continue
        if all(v == 0 for v in Ccols[x]):
            continue
        # coefficients of x in the basis
        Bm = [[Fr(Ccols[b][i]) for b in basis] for i in range(len(Ccols[x]))]
        sol = solve_exact(Bm, [Fr(v) for v in Ccols[x]])
        for b, cb in zip(basis, sol):
            if cb != 0:
                par[f(b)] = f(x)
    return r, len({f(e) for e in S})


def solve_exact(Bm, rhs):
    m, k = len(Bm), len(Bm[0])
    A = [row[:] + [rhs[i]] for i, row in enumerate(Bm)]
    piv = []
    r = 0
    for c in range(k):
        p_ = next((i for i in range(r, m) if A[i][c] != 0), None)
        if p_ is None:
            continue
        A[r], A[p_] = A[p_], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fct = A[i][c]
                A[i] = [x - fct * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    sol = [Fr(0)] * k
    for i, c in enumerate(piv):
        sol[c] = A[i][k]
    return sol


# ------------------------------------------------------------------ numerator evaluation mod p
class Num:
    def __init__(self, nv, edges, H, T, words=()):
        self.nv, self.edges, self.H, self.T = nv, edges, H, T
        G = vlib.Graph(nv, edges)
        self.B = np.array(G.incidence(), dtype=np.int64)
        self.C = np.array(G.cycle_matrix(), dtype=np.int64)
        self.N = len(edges)
        self.n = self.C.shape[0]
        self.V1 = nv - 1
        self.lam = np.array([[nrng.integers(1, P) for _ in range(H)] for _ in range(self.V1)], dtype=np.int64)
        self.words = list(words)

    def U_y(self, t):
        Pn = t.shape[0]
        N, n, V1, H = self.N, self.n, self.V1, self.H
        tinv = invm(t)
        Lam = np.zeros((Pn, V1, V1), dtype=np.int64)
        for a in range(V1):
            for b in range(V1):
                acc = np.zeros(Pn, dtype=np.int64)
                for e in range(N):
                    c = int(self.B[e, a] * self.B[e, b])
                    if c:
                        acc = (acc + c * tinv[:, e]) % P
                Lam[:, a, b] = acc
        phi = solve_mod(Lam, np.broadcast_to(self.lam, (Pn, V1, H)).copy()) if H else np.zeros((Pn, V1, 0), dtype=np.int64)
        y = np.zeros((Pn, N, H), dtype=np.int64)
        for e in range(N):
            acc = np.zeros((Pn, H), dtype=np.int64)
            for a in range(V1):
                c = int(self.B[e, a])
                if c:
                    acc = (acc + c * phi[:, a, :]) % P
            y[:, e, :] = acc * tinv[:, e, None] % P
        M = np.zeros((Pn, n, n), dtype=np.int64)
        for r in range(n):
            for s in range(n):
                acc = np.zeros(Pn, dtype=np.int64)
                for e in range(N):
                    c = int(self.C[r, e] * self.C[s, e])
                    if c:
                        acc = (acc + (c % P) * t[:, e]) % P
                M[:, r, s] = acc
        return M, det_mod(M), y, tinv

    def value(self, t, kU=0):
        """p = U^n D_W prod_m (U y) / U^{kU}  at points t (Pn, N), D_W from the coefficient of dt_{I minus 0}."""
        Pn = t.shape[0]
        N, n, H = self.N, self.n, self.H
        M, U, y, tinv = self.U_y(t)
        rows = []
        for i in range(H):
            for r in range(n):
                rows.append([(int(self.C[r, e]) % P) * y[:, e, i] % P for e in range(1, N)])
        if self.T == 0:
            Mp = np.zeros((Pn, n * H, N - 1), dtype=np.int64)
            for k, row in enumerate(rows):
                for j in range(N - 1):
                    Mp[:, k, j] = row[j]
            W = det_mod(Mp)
        else:
            W = self.pf_wedge(M, rows, Pn)
        val = W * tinv[:, 0] % P * powm(U, n) % P
        for (e, i) in self.words:
            val = val * (U * y[:, e, i] % P) % P
        if kU:
            val = val * invm(powm(U, kU)) % P
        return val

    def pf_wedge(self, M, rows, Pn):
        """coefficient of dt_{1..N-1} in Pf(A) ^ prod rows, A = -1/2 dM M^{-1} dM, n = 4 (or 2)."""
        N, n = self.N, self.n
        Mi = solve_mod(M, np.broadcast_to(np.eye(n, dtype=np.int64), (Pn, n, n)).copy())
        half = (P + 1) // 2
        Cs = self.C
        # A_rs^{ef} (e<f) = -1/2 sum_ab Mi_ab (C_re C_ae C_bf C_sf - C_rf C_af C_be C_se)
        Acoef = {}
        for r in range(n):
            for s in range(n):
                for e in range(1, N):
                    for f in range(e + 1, N):
                        acc = np.zeros(Pn, dtype=np.int64)
                        for a in range(n):
                            for b in range(n):
                                c = int(Cs[r, e] * Cs[a, e] * Cs[b, f] * Cs[s, f] - Cs[r, f] * Cs[a, f] * Cs[b, e] * Cs[s, e])
                                if c:
                                    acc = (acc + (c % P) * Mi[:, a, b]) % P
                        Acoef[(r, s, e, f)] = (P - acc) * half % P
        edges_ = list(range(1, N))

        def two(r, s, e, f):
            if e < f:
                return Acoef[(r, s, e, f)]
            return (P - Acoef[(r, s, f, e)]) % P
        if n == 2:
            pairings = [((0, 1),)]
            signs = [1]
        else:
            pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
            signs = [1, -1, 1]
        k = n
        total = np.zeros(Pn, dtype=np.int64)
        nrows = len(rows)
        for Ssub in itertools.combinations(range(N - 1), k):
            Sset = set(Ssub)
            rest = [j for j in range(N - 1) if j not in Sset]
            # sign of permutation (Ssub, rest)
            perm = list(Ssub) + rest
            inv_ = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])
            # Pf coefficient on dt_Ssub: sum over pairings and assignments of the 2-forms to ordered edge pairs
            pf = np.zeros(Pn, dtype=np.int64)
            Es = [edges_[j] for j in Ssub]
            for pr, sg in zip(pairings, signs):
                for perm_e in itertools.permutations(range(k)):
                    # term: prod_q A_{pr_q}^{E[perm_e[2q]], E[perm_e[2q+1]]} with sign of perm_e; each 2-form coefficient
                    # counted for ordered pairs -> factor 1/2 per pair
                    s_perm = sum(1 for i in range(k) for j in range(i + 1, k) if perm_e[i] > perm_e[j])
                    term = np.ones(Pn, dtype=np.int64)
                    for q, (r, s) in enumerate(pr):
                        e1, e2 = Es[perm_e[2 * q]], Es[perm_e[2 * q + 1]]
                        term = term * two(r, s, e1, e2) % P
                    if (sg < 0) ^ (s_perm % 2 == 1):
                        term = (P - term) % P
                    pf = (pf + term) % P
            pf = pf * pow(pow(2, k // 2, P), P - 2, P) % P
            if nrows:
                Mp = np.zeros((Pn, nrows, nrows), dtype=np.int64)
                for a_, row in enumerate(rows):
                    for b_, j in enumerate(rest):
                        Mp[:, a_, b_] = row[j]
                dW = det_mod(Mp)
            else:
                dW = np.ones(Pn, dtype=np.int64)
            term = pf * dW % P
            if inv_ % 2:
                term = (P - term) % P
            total = (total + term) % P
        return total


# ------------------------------------------------------------------ interpolation
def vand_inv(nodes):
    k = len(nodes)
    return inv_small([[pow(int(x), j, P) for j in range(k)] for x in nodes])


def interpolate(num, b, kU=0, chunk=4096):
    N = num.N
    nodes = [int(x) for x in nrng.integers(2, P, size=b)]
    nvar = N - 1
    npts = b ** nvar
    vals = np.zeros(npts, dtype=np.int64)
    nodes_a = np.array(nodes, dtype=np.int64)
    for start in range(0, npts, chunk):
        idx = np.arange(start, min(npts, start + chunk))
        t = np.ones((len(idx), N), dtype=np.int64)
        r = idx.copy()
        for j in range(nvar - 1, -1, -1):
            t[:, 1 + j] = nodes_a[r % b]
            r //= b
        vals[start:start + len(idx)] = num.value(t, kU)
    A = vals.reshape((b,) * nvar)
    Vi = np.array(vand_inv(nodes), dtype=np.int64)
    for ax in range(nvar):
        A = np.moveaxis(A, ax, 0)
        out = np.zeros_like(A)
        for k in range(b):
            acc = np.zeros(A.shape[1:], dtype=np.int64)
            for l in range(b):
                acc = (acc + int(Vi[k, l]) * A[l] % P) % P
            out[k] = acc
        A = np.moveaxis(out, 0, ax)
    nzidx = np.argwhere(A != 0)
    coefs = A[tuple(nzidx.T)]
    # validation at random points
    tr = nrng.integers(2, P, size=(25, N)).astype(np.int64)
    tr[:, 0] = 1
    direct = num.value(tr, kU)
    pw = [np.ones((25, len(nzidx)), dtype=np.int64)]
    ev = np.ones((25, len(nzidx)), dtype=np.int64)
    for j in range(nvar):
        ex = nzidx[:, j]
        col = np.ones((25, len(nzidx)), dtype=np.int64)
        for d in range(1, b):
            mask = ex >= d
            col = np.where(mask[None, :], col * tr[:, 1 + j][:, None] % P, col)
        ev = ev * col % P
    interp = (ev * coefs[None, :] % P).sum(axis=1) % P
    return nzidx, coefs, bool(np.all(interp == direct % P))


def measure_kU(nzidx, coefs, num, kmax=3):
    import sympy
    N = num.N
    gens = sympy.symbols("x1:%d" % N)
    fpoly = sympy.Poly.from_dict({tuple(int(x) for x in a): int(c) for a, c in zip(nzidx, coefs)}, gens, modulus=P)
    # U dehomogenised at t_0 = 1, exact integer polynomial
    n = num.n
    t0 = sympy.Integer(1)
    ts = [t0] + list(gens)
    Mx = sympy.Matrix(n, n, lambda r, s: sum(int(num.C[r, e] * num.C[s, e]) * ts[e] for e in range(N)))
    Up = sympy.Poly(Mx.det(), gens, modulus=P)
    k = 0
    cur = fpoly
    while k < kmax:
        q, r = cur.div(Up)
        if not r.is_zero:
            break
        cur = q
        k += 1
    return k


# ------------------------------------------------------------------ B-set
def bounded_compositions(total, parts, cap):
    out = []

    def rec(i, rem, acc):
        if i == parts - 1:
            if rem <= cap:
                out.append(acc + [rem])
            return
        for v in range(0, min(cap, rem) + 1):
            if rem - v <= cap * (parts - i - 1):
                rec(i + 1, rem - v, acc + [v])
    rec(0, total, [])
    return np.array(out, dtype=np.int64).reshape(-1, parts)


def chain_union_bounds(Ccols, Ch, b):
    """for every nonempty set of chains: (indicator over chains, b r*(S) - cc*(S)) with S = union."""
    out = []
    for r in range(1, len(Ch) + 1):
        for sub in itertools.combinations(range(len(Ch)), r):
            S = [e for c in sub for e in Ch[c]]
            rr, cc = matroid_rc(Ccols, S)
            ind = np.zeros(len(Ch), dtype=np.int64)
            ind[list(sub)] = 1
            out.append((ind, rr, cc))
    return out


def Bset(Ch, cub, b, dd):
    if dd < 0 or b < 1:
        return np.zeros((0, len(Ch)), dtype=np.int64)
    cand = bounded_compositions(dd, len(Ch), b - 1)
    ok = np.ones(len(cand), dtype=bool)
    for ind, rr, cc in cub:
        ok &= (cand @ ind) <= b * rr - cc
    return cand[ok]


def coef_x(dd, b, k):
    poly = [1]
    for _ in range(k):
        new = [0] * (len(poly) + b - 1)
        for i, c in enumerate(poly):
            for j in range(b):
                new[i + j] += c
        poly = new
    return poly[dd] if dd < len(poly) else 0


def monomial_bound(Bs, Ch):
    tot = 0
    for beta in Bs:
        pr = 1
        for c, bc in zip(Ch, beta):
            pr *= math.comb(int(bc) + len(c) - 1, len(c) - 1)
        tot += pr
    return tot


# ------------------------------------------------------------------ main loop
def run_case(name, nv, edges, H, T, words=()):
    t1 = time.time()
    N = len(edges)
    D = H + T
    num = Num(nv, edges, H, T, words)
    n = num.n
    adm = local_admissible(nv, edges, D)
    Ch = chains(nv, edges)
    Ccols = [[int(num.C[r, e]) for r in range(n)] for e in range(N)]
    mm = len(words)
    b0 = n + mm
    dd0 = n * n - 1 - n * T // 2 + n * mm
    # homogeneity / degree d at kU = 0
    tr = nrng.integers(2, P, size=(6, N)).astype(np.int64)
    mu = int(nrng.integers(2, P))
    v1 = num.value(tr)
    v2 = num.value(tr * mu % P)
    homog = bool(np.all(v2 == v1 * pow(mu, dd0, P) % P)) and bool(np.any(v1 != 0))
    nzidx, coefs, valid = interpolate(num, b0)
    kU = measure_kU(nzidx, coefs, num)
    if kU:
        nzidx, coefs, valid2 = interpolate(num, b0 - kU, kU)
        valid = valid and valid2
    b = n - kU + mm
    dd = n * n - 1 - n * T // 2 + n * (mm - kU)
    tot = nzidx.sum(axis=1)
    a0 = dd - tot
    supp = np.concatenate([a0[:, None], nzidx], axis=1)
    okdeg = bool(np.all(a0 >= 0))
    # per-edge, chain, all S
    abar = np.stack([supp[:, c].sum(axis=1) for c in Ch], axis=1)
    okc = True
    for ci, c in enumerate(Ch):
        okc &= bool(np.all(abar[:, ci] <= b - 1))
        for e in c:
            okc &= bool(np.all(supp[:, e] <= abar[:, ci]))
    worstS = None
    nS = 0
    okS = True
    for r in range(1, N + 1):
        for S in itertools.combinations(range(N), r):
            rr, cc = matroid_rc(Ccols, S)
            mx = int(supp[:, list(S)].sum(axis=1).max())
            nS += 1
            if mx > b * rr - cc:
                okS = False
                worstS = (S, mx, b * rr - cc)
            elif mx == b * rr - cc and worstS is None:
                pass
    # alpha
    fact = [math.factorial(k) % P for k in range(dd + 2)]
    groups = {}
    for row, c in zip(supp, coefs):
        beta = tuple(int(row[cc_].sum()) for cc_ in Ch)
        w = int(c)
        for x in row:
            w = w * fact[int(x)] % P
        groups[beta] = (groups.get(beta, 0) + w) % P
    nalpha = sum(1 for v in groups.values() if v)
    cub = chain_union_bounds(Ccols, Ch, b)
    Bs = Bset(Ch, cub, b, dd)
    nB = len(Bs)
    xb = coef_x(dd, b, len(Ch))
    mb = monomial_bound(Bs, Ch)
    binom = math.comb(dd + N - 1, N - 1)
    nmono = len(supp)
    okcount = nalpha <= nB <= xb <= b ** (3 * n - 3) and nmono <= mb <= binom
    inB = all(np.any(np.all(Bs == np.array(beta), axis=1)) for beta in groups) if nB else not groups
    # k_U -> k_U + 1 monotonicity of |B| and the monomial bound
    mono = True
    prev = None
    for k in range(0, n + mm):
        bk, dk = n - k + mm, n * n - 1 - n * T // 2 + n * (mm - k)
        if bk < 1 or dk < 0:
            break
        Bk = Bset(Ch, chain_union_bounds(Ccols, Ch, bk), bk, dk)
        cur = (len(Bk), monomial_bound(Bk, Ch))
        if prev is not None:
            mono &= cur[0] <= prev[0] and cur[1] <= prev[1]
        prev = cur
    ok = adm and homog and valid and okdeg and okc and okS and okcount and inB and mono
    check(name, ok, "adm %s; N=%d n=%d |Ch|=%d |m|=%d; deg d=%d homogeneous %s; interpolation valid %s; k_U=%d b=%d; "
          "a_e<=abar_c<=b-1 %s; S-bounds %d sets %s%s; #alpha=%d <= |B|=%d <= [x^d]=%d <= b^(3n-3)=%d; "
          "#t^a=%d <= %d <= C(d+N-1,N-1)=%d; beta(supp) in B %s; k_U->k_U+1 monotone %s; %.1fs"
          % (adm, N, n, len(Ch), mm, dd, homog, valid, kU, b, okc, nS, okS, "" if okS else " worst %s" % (worstS,),
             nalpha, nB, xb, b ** (3 * n - 3), nmono, mb, binom, inB, mono, time.time() - t1))
    return dict(kU=kU, nalpha=nalpha, nB=nB, nmono=nmono, mb=mb, xb=xb, max_ae=int(supp.max()), b=b)


head("prop:nspcost: K4 family (n=3), T=0")
res = []
res.append(run_case("K4 (2,1^5), (H,T)=(2,0), |m|=0", *k4_sub([2, 1, 1, 1, 1, 1]), 2, 0))
res.append(run_case("K4 (1,1,1,1,1,2), (2,0), |m|=0 (other edge)", *k4_sub([1, 1, 1, 1, 1, 2]), 2, 0))
res.append(run_case("K4 (2,1^5), (2,0), |m|=1", *k4_sub([2, 1, 1, 1, 1, 1]), 2, 0, words=[(3, 0)]))
res.append(run_case("K4 (2,1^5), (2,0), |m|=2", *k4_sub([2, 1, 1, 1, 1, 1]), 2, 0, words=[(0, 1), (5, 0)]))
pats = []
for lens in itertools.product(range(1, 5), repeat=6):
    if sum(lens) != 10:
        continue
    nv_, ed_ = k4_sub(list(lens))
    if local_admissible(nv_, ed_, 3):
        pats.append(lens)
canon = []
perms = [p for p in itertools.permutations(range(4))]
base = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
seen = set()
for lens in pats:
    key = min(tuple(lens[base.index(tuple(sorted((pm[p], pm[q]))))] for (p, q) in base) for pm in perms)
    if key not in seen:
        seen.add(key)
        canon.append(lens)
log("   K4 with N=10, D=3: %d admissible subdivision patterns, %d up to symmetry: %s" % (len(pats), len(canon), canon))
for lens in canon[:3]:
    res.append(run_case("K4 %s, (3,0), |m|=0" % (lens,), *k4_sub(list(lens)), 3, 0))
head("prop:nspcost: prism, K33 (n=4)")
res.append(run_case("prism, (2,0), |m|=0", 6, PRISM, 2, 0))
res.append(run_case("K33, (2,0), |m|=0", 6, K33, 2, 0))
res.append(run_case("prism, (1,1), |m|=0 (T=1)", 6, PRISM, 1, 1))
res.append(run_case("K33, (1,1), |m|=0 (T=1)", 6, K33, 1, 1))
check("max a_e = b-1 attained (origin remark) in every run", all(r["max_ae"] == r["b"] - 1 for r in res),
      str([(r["max_ae"], r["b"]) for r in res]))

head("calc:nspcost a-priori rows (k_U=0, |m|=0): |B|, [x^d](1+..+x^{b-1})^{|Ch|}, sum_B prod binom, C(d+N-1,N-1)")


def apriori(nv, edges, H, T):
    G = vlib.Graph(nv, edges)
    C = G.cycle_matrix()
    n = len(C)
    N = len(edges)
    Ccols = [[C[r][e] for r in range(n)] for e in range(N)]
    Ch = chains(nv, edges)
    b, dd = n, n * n - 1 - n * T // 2
    Bs = Bset(Ch, chain_union_bounds(Ccols, Ch, b), b, dd)
    return len(Bs), coef_x(dd, b, len(Ch)), monomial_bound(Bs, Ch), math.comb(dd + N - 1, N - 1)


rows = [("K4 (2,1^5), (2,0)", k4_sub([2, 1, 1, 1, 1, 1]), 2, 0, (66, 90, 154, 3003)),
        ("prism, (2,0)", (6, PRISM), 2, 0, (12633, 27876, 12633, 490314)),
        ("K33, (2,0)", (6, K33), 2, 0, (16491, 27876, 16491, 490314))]
for name, (nv_, ed_), H, T, exp in rows:
    got = apriori(nv_, ed_, H, T)
    check("calc:nspcost row %s" % name, got == exp, "computed %s, text %s" % (got, exp))
got5 = (coef_x(24, 5, 11), math.comb(24 + 10, 10))
check("row n=5, |Ch|=11, (2,0): [x^d] = 3755070, C(d+N-1,N-1) = 1.3e8 (graph-independent entries)",
      got5[0] == 3755070 and round(got5[1] / 1e8, 1) == 1.3, "computed %s" % (got5,))
def cubic_multigraphs(nv):
    import v10_lib
    out = {}

    def rec(deg, ed):
        v = next((x for x in range(nv) if deg[x] < 3), None)
        if v is None:
            c = v10_lib.canon(nv, ed)
            if c not in out:
                out[c] = list(ed)
            return
        for w in range(v + 1, nv):
            if deg[w] < 3 and (not ed or (v, w) >= ed[-1]):
                deg[v] += 1
                deg[w] += 1
                rec(deg, ed + [(v, w)])
                deg[v] -= 1
                deg[w] -= 1
    rec([0] * nv, [])
    return [e for e in out.values() if local_admissible(nv, e, 2) or True]


CUBIC6 = cubic_multigraphs(6)
log("   loopless cubic multigraphs on 6 vertices: %d" % len(CUBIC6))
match = []
seen_vals = set()
for gname, ged in [("prism", PRISM), ("K33", K33)] + [("cubic%d" % i, e) for i, e in enumerate(CUBIC6)]:
    for i, j in itertools.combinations(range(9), 2):
        lens = [1] * 9
        lens[i] = lens[j] = 3
        nv_, ed_ = subdivide(6, ged, lens)
        if not local_admissible(nv_, ed_, 3):
            continue
        got = apriori(nv_, ed_, 2, 1)
        seen_vals.add((gname, got[0], got[2]))
        if got == (13641, 30276, 385383, 5200300):
            match.append((gname, ged, i, j))
check("row n=4 (3^2,1^7), (2,1): some admissible placement on a 6-vertex cubic skeleton (prism, K33, 9 cubic multigraphs) gives (13641, 30276, 385383, 5.2e6)",
      len(match) > 0, "matches: %s; |B|, sum values seen: %s" % (match[:4], sorted({(a, c) for _, a, c in seen_vals})[:12]))

C0264 = [(0, 1), (0, 4), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 8), (5, 9), (6, 8), (6, 9), (7, 8), (7, 9)]
gotC = apriori(10, C0264, 2, 1)
chC = sorted(len(c) for c in chains(10, C0264))
check("row n=4 (3^2,1^7), (2,1) on C0264 = D3n4-2 (edge list from atlas/values_computed.json): chains (3^2,1^7), admissible, "
      "(13641, 30276, 385383, 5200300)", gotC == (13641, 30276, 385383, 5200300) and chC == [1] * 7 + [3, 3]
      and local_admissible(10, C0264, 3), "computed %s, chain lengths %s" % (gotC, chC))

log("=" * 100)
log("v11c: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
