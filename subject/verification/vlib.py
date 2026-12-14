"""Independent library for subject/verification (does not import htk).

Graphs: vertices 0..nv-1, edges (e0, e1) oriented, root given (default nv-1).
B[e][j] = delta(v_j, e0) - delta(v_j, e1), v_j the non-root vertices in increasing order.
Cycle basis: BFS spanning tree from the root, fundamental cycles, first row negated if det(B^T;C)<0.
Forms: dict {bitmask of dt_e: coefficient}; generic field (Fraction, int, float, mpf).
"""
import itertools
import math
from fractions import Fraction as Fr


# ---------------------------------------------------------------- linear algebra
def det(A):
    n = len(A)
    if n == 0:
        return 1
    A = [list(r) for r in A]
    d = 1
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if A[p][c] == 0:
            return 0 * d
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d = d * A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / A[c][c]
                for k in range(c, n):
                    A[r][k] = A[r][k] - f * A[c][k]
    return d


def det_int(A):
    """Bareiss, exact for integer matrices."""
    n = len(A)
    if n == 0:
        return 1
    A = [list(r) for r in A]
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if A[r][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def inv(A):
    n = len(A)
    M = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if M[p][c] == 0:
            raise ZeroDivisionError("singular")
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def transpose(A):
    return [list(r) for r in zip(*A)]


def adjugate_int(A):
    n = len(A)
    if n == 1:
        return [[1]]
    adj = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[A[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            adj[j][i] = (-1) ** (i + j) * det_int(minor)
    return adj


# ---------------------------------------------------------------- graphs
class Graph:
    def __init__(self, nv, edges, root=None):
        self.nv = nv
        self.edges = [tuple(e) for e in edges]
        self.N = len(self.edges)
        self.root = nv - 1 if root is None else root
        self.nonroot = [v for v in range(nv) if v != self.root]
        self.n = self.N - nv + 1

    def incidence(self):
        col = {v: j for j, v in enumerate(self.nonroot)}
        B = [[0] * (self.nv - 1) for _ in range(self.N)]
        for e, (a, b) in enumerate(self.edges):
            if a in col:
                B[e][col[a]] += 1
            if b in col:
                B[e][col[b]] -= 1
        return B

    def connected(self):
        seen, stack = {0}, [0]
        adj = {v: [] for v in range(self.nv)}
        for a, b in self.edges:
            adj[a].append(b)
            adj[b].append(a)
        while stack:
            v = stack.pop()
            for w in adj[v]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return len(seen) == self.nv

    def bfs_tree(self):
        """BFS from the root, edges scanned in reverse order (differs from Kruskal in edge order)."""
        parent_edge = {self.root: None}
        order = [self.root]
        i = 0
        while i < len(order):
            v = order[i]
            i += 1
            for e in reversed(range(self.N)):
                a, b = self.edges[e]
                for x, y in ((a, b), (b, a)):
                    if x == v and y not in parent_edge:
                        parent_edge[y] = e
                        order.append(y)
        assert len(parent_edge) == self.nv, "disconnected"
        return parent_edge

    def cycle_matrix(self, positive=True):
        pe = self.bfs_tree()
        tree = {e for e in pe.values() if e is not None}
        cot = [e for e in range(self.N) if e not in tree]

        def path_to_root(v):
            out = []
            while pe[v] is not None:
                e = pe[v]
                a, b = self.edges[e]
                w = a if b == v else b
                out.append((e, v, w))  # step v -> w along tree edge e
                v = w
            return out

        C = []
        for c in cot:
            z = [0] * self.N
            a, b = self.edges[c]
            z[c] += 1  # flow a -> b on c, return b -> a through the tree
            for e, x, w in path_to_root(b):
                z[e] += 1 if self.edges[e] == (x, w) else -1
            for e, x, w in path_to_root(a):
                z[e] -= 1 if self.edges[e] == (x, w) else -1
            C.append(z)
        B = self.incidence()
        for row in C:
            for j in range(self.nv - 1):
                assert sum(row[e] * B[e][j] for e in range(self.N)) == 0
        if positive and C:
            d = det_int(transpose(B) + C)
            assert d != 0
            if d < 0:
                C[0] = [-x for x in C[0]]
        return C

    def spanning_trees(self):
        out = []
        for S in itertools.combinations(range(self.N), self.nv - 1):
            par = list(range(self.nv))

            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            ok = True
            for e in S:
                a, b = self.edges[e]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if ok:
                out.append(S)
        return out

    def kirchhoff_monomials(self):
        """U = sum over spanning trees T of prod_{e not in T} t_e ; returns list of complements."""
        return [tuple(e for e in range(self.N) if e not in set(T)) for T in self.spanning_trees()]


def U_from_monomials(mons, t):
    s = 0
    for m in mons:
        p = 1
        for e in m:
            p = p * t[e]
        s = s + p
    return s


# ---------------------------------------------------------------- forms
def wsign(ka, kb):
    s = 0
    x = kb
    while x:
        low = x & -x
        j = low.bit_length() - 1
        s += (ka >> (j + 1)).bit_count()
        x ^= low
    return -1 if s & 1 else 1


def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if ka & kb:
                continue
            k = ka | kb
            v = va * vb
            if wsign(ka, kb) < 0:
                v = -v
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def wedge_top(a, b, full):
    """coefficient dict of a^b restricted to keys == full (fast complement lookup)."""
    out = 0
    for ka, va in a.items():
        kb = full ^ ka
        if kb & ka == 0 and kb in b and (ka | kb) == full:
            v = va * b[kb]
            out += v if wsign(ka, kb) > 0 else -v
    return out


def fadd(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v != 0}


def fscale(a, c):
    return {k: c * v for k, v in a.items() if c * v != 0}


def oneform(vec):
    return {1 << e: v for e, v in enumerate(vec) if v != 0}


def wedge_all(forms):
    out = {0: 1}
    for f in forms:
        out = wedge(out, f)
        if not out:
            return {}
    return out


def pfaff(A, idx=None, memo=None):
    """Pfaffian of an antisymmetric matrix of even forms A[r][s] (dicts)."""
    if idx is None:
        idx = tuple(range(len(A)))
        memo = {}
    if len(idx) == 0:
        return {0: 1}
    if len(idx) % 2:
        return {}
    if idx in memo:
        return memo[idx]
    first = idx[0]
    out = {}
    for p in range(1, len(idx)):
        rest = idx[1:p] + idx[p + 1:]
        term = wedge(A[first][idx[p]], pfaff(A, rest, memo))
        out = fadd(out, term, 1 if p % 2 == 1 else -1)
    memo[idx] = out
    return out


def contract_E(form, t):
    """iota_E of a form, E = sum t_e d/dt_e."""
    out = {}
    for k, v in form.items():
        bits = [j for j in range(k.bit_length()) if k >> j & 1]
        for pos, j in enumerate(bits):
            kk = k ^ (1 << j)
            val = v * t[j]
            out[kk] = out.get(kk, 0) + (val if pos % 2 == 0 else -val)
    return {k: v for k, v in out.items() if v != 0}


# ---------------------------------------------------------------- kernel form
def network(G, t, lam, kappa=None, C=None):
    """lam: list over non-root vertices of H-vectors (or None); kappa likewise T-vectors."""
    B = G.incidence()
    N, V1 = G.N, G.nv - 1
    tinv = [1 / x for x in t]
    Lam = [[sum(B[e][a] * tinv[e] * B[e][b] for e in range(N)) for b in range(V1)] for a in range(V1)]
    Li = inv(Lam)
    out = {"B": B, "Lam": Lam, "Laminv": Li}

    def currents(src):
        if src is None:
            return None
        k = len(src[0])
        phi = [[sum(Li[a][b] * src[b][i] for b in range(V1)) for i in range(k)] for a in range(V1)]
        return [[tinv[e] * sum(B[e][a] * phi[a][i] for a in range(V1)) for i in range(k)] for e in range(N)]
    out["y"] = currents(lam)
    out["w"] = currents(kappa)
    if C is None:
        C = G.cycle_matrix()
    out["C"] = C
    n = len(C)
    M = [[sum(C[r][e] * t[e] * C[s][e] for e in range(N)) for s in range(n)] for r in range(n)]
    out["M"] = M
    out["U"] = det(M)
    out["Minv"] = inv(M) if n else []
    if kappa is not None:
        w = out["w"]
        out["P"] = sum(t[e] * sum(x * x for x in w[e]) for e in range(N))
    else:
        out["P"] = 0
    return out


def curvature(net, N):
    """A[r][s] = -1/2 sum_{ab} dM_ra Minv_ab ^ dM_bs as 2-form dicts."""
    C, Mi = net["C"], net["Minv"]
    n = len(C)
    dM = [[oneform([C[r][e] * C[a][e] for e in range(N)]) for a in range(n)] for r in range(n)]
    half = Fr(1, 2) if isinstance(Mi[0][0], (Fr, int)) else 0.5
    A = [[{} for _ in range(n)] for _ in range(n)]
    for r in range(n):
        for s in range(n):
            acc = {}
            for a in range(n):
                for b in range(n):
                    if Mi[a][b] != 0:
                        acc = fadd(acc, wedge(fscale(dM[r][a], Mi[a][b]), dM[b][s]))
            A[r][s] = fscale(acc, -half)
    return A, dM


def gauss_moment_real(A, psibar_rows):
    """real part of G = <prod_r (i psibar_r + delta psi_r)>, G = i^n * result.
    psibar_rows: list of n one-form dicts (or None for kappa=0)."""
    n = len(A)
    out = {}
    for k in range(0, n + 1, 2):
        for S in itertools.combinations(range(n), k):
            Sset = set(S)
            if psibar_rows is None and k < n:
                continue
            eps = sum(sum(1 for r2 in range(n) if r2 not in Sset and r2 > r) for r in S)
            sgn = (-1) ** (eps + k // 2)
            sub = [[A[a][b] for b in S] for a in S]
            pf = pfaff(sub)
            rest = [psibar_rows[r] for r in range(n) if r not in Sset] if k < n else []
            term = wedge(wedge_all(rest), pf)
            out = fadd(out, term, sgn)
    return out


def kernel_form(G, t, H, T, lam=None, kappa=None, C=None):
    """Returns (W, net) with Omega^kappa = i^{nT} e^{-P} U^{-H-T/2} W, W = prod_mu G_real^mu ^ prod_{i,r} psi^i_r."""
    net = network(G, t, lam, kappa, C)
    N = G.N
    C = net["C"]
    n = len(C)
    y, w = net["y"], net["w"]
    W = {0: 1}
    if T:
        A, _ = curvature(net, N)
        for mu in range(T):
            pb = None
            if kappa is not None:
                pb = [oneform([C[r][e] * w[e][mu] for e in range(N)]) for r in range(n)]
            W = wedge(W, gauss_moment_real(A, pb))
    for i in range(H):
        for r in range(n):
            W = wedge(W, oneform([C[r][e] * y[e][i] for e in range(N)]))
    return W, net


def density_from_top(W, t, N, check=True):
    """W = D_W(t) iota_E vol ; returns D_W. Checks consistency over all e if check."""
    full = (1 << N) - 1
    vals = []
    for e in range(N):
        c = W.get(full ^ (1 << e), 0)
        vals.append((-1) ** e * c / t[e])
    if check:
        for v in vals[1:]:
            assert abs(v - vals[0]) <= 1e-9 * (1 + abs(vals[0])) if not isinstance(v, (Fr, int)) else v == vals[0], (vals)
    return vals[0]


# ---------------------------------------------------------------- numerics
def de_nodes_halfline(h, vmax):
    """t = exp(pi/2 sinh v) on (0,inf); returns lists (t, weight) with weight = h * dt/dv."""
    import numpy as np
    v = np.arange(-vmax, vmax + h / 2, h)
    s = np.pi / 2 * np.sinh(v)
    tt = np.exp(s)
    wt = h * tt * np.pi / 2 * np.cosh(v)
    return tt, wt


def projective_integral_np(f, nvar, h=0.1, vmax=4.0, chunk=400000):
    """int over (0,inf)^nvar of f(T) dT, T array (npts, nvar); DE product rule (numpy)."""
    import numpy as np
    tt, wt = de_nodes_halfline(h, vmax)
    m = len(tt)
    total = 0.0
    npts = m ** nvar
    for start in range(0, npts, chunk):
        idx = np.arange(start, min(npts, start + chunk))
        digits = []
        x = idx.copy()
        for _ in range(nvar):
            digits.append(x % m)
            x //= m
        Tm = np.stack([tt[d] for d in digits], axis=1)
        Wm = np.prod(np.stack([wt[d] for d in digits], axis=1), axis=1)
        total += float(np.sum(f(Tm) * Wm))
    return total
