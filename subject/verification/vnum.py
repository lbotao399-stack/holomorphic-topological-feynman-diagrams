"""Vectorized (numpy, float64) evaluation of top-degree kernel coefficients, written from Definitions
def:network, def:cycles, def:forms, def:kernel. Validated against vlib (exact) in v2_uv_limit.py.

For an (N-1)-form w = alpha_1 ^ ... ^ alpha_{N-1} (rows R) the coefficient of wedge_{f != e} dt_f is det R[:, f != e].
"""
import numpy as np


class NetNP:
    """Currents by the Kirchhoff tree average y = sum_T w_T y^T / sum_T w_T, w_T = prod_{f not in T} t_f
    (numerically stable for widely separated t); y^T the unique flow on the spanning tree T (exact, Fractions)."""

    def __init__(self, G, C=None):
        import vlib as L
        from fractions import Fraction as Fr
        self.G = G
        Bi = G.incidence()
        self.B = np.array(Bi, dtype=float)                     # N x V1
        self.C = np.array(G.cycle_matrix() if C is None else C, dtype=float)  # n x N
        self.N = G.N
        self.n = self.C.shape[0]
        self.trees = G.spanning_trees()
        comp = np.zeros((len(self.trees), self.N))
        self.treeinv = []
        for k, T in enumerate(self.trees):
            for f in range(self.N):
                if f not in T:
                    comp[k, f] = 1.0
            BT = [[Fr(Bi[e][a]) for a in range(G.nv - 1)] for e in T]       # rows: tree edges
            self.treeinv.append((T, L.inv(L.transpose(BT))))                # (B_T^T)^{-1}
        self.comp = comp

    def tree_flows(self, src):
        """(nTrees, N, k) flows on each tree with B^T y = src (src: (V1,k) array of floats)."""
        out = np.zeros((len(self.trees), self.N, src.shape[1]))
        for k, (T, Binv) in enumerate(self.treeinv):
            Bm = np.array([[float(x) for x in row] for row in Binv])
            yT = Bm @ src
            for j, e in enumerate(T):
                out[k, e, :] = yT[j]
        return out

    def weights(self, T):
        logw = np.log(T) @ self.comp.T                  # (P, nTrees)
        m = logw.max(axis=1, keepdims=True)
        w = np.exp(logw - m)
        s = w.sum(axis=1, keepdims=True)
        return w / s, (m[:, 0] + np.log(s[:, 0]))       # normalized weights, log U

    def solve(self, T, src):
        w, logU = self.weights(T)
        flows = self.tree_flows(np.asarray(src, dtype=float))
        return np.einsum('pt,tek->pek', w, flows), logU, None

    def top_coeff(self, T, H, Tt, lam=None, kappa=None, ins=None, drop=None):
        """coefficient c_drop of wedge_{f != drop} dt_f in Omega^kappa * prod y^m  (real part / i^{nT}).
        Tt in {0,1}; for Tt=1 only n=2 is implemented. ins: list of (e,i) current insertions.
        Returns (coefficient array (P,), U)."""
        P = T.shape[0]
        N, n, C = self.N, self.n, self.C
        e0 = N - 1 if drop is None else drop
        keep = [f for f in range(N) if f != e0]
        M = np.einsum('re,pe,se->prs', C, T, C)
        _, logU = self.weights(T)
        U = np.exp(logU)
        rows = []
        if H:
            y, _, _ = self.solve(T, np.asarray(lam, dtype=float))
            for i in range(H):
                for r in range(n):
                    rows.append(C[r][None, :] * y[:, :, i])
        pref = np.exp((-H - Tt / 2.0) * logU)
        if ins:
            for (e, i) in ins:
                pref = pref * y[:, e, i]
        if Tt == 0:
            R = np.stack(rows, axis=1)[:, :, keep]
            return pref * np.linalg.det(R), U
        assert Tt == 1 and n == 2
        Minv = np.stack([np.stack([M[:, 1, 1], -M[:, 0, 1]], axis=1), np.stack([-M[:, 1, 0], M[:, 0, 0]], axis=1)], axis=1) / U[:, None, None]
        dM = [[C[r] * C[a] for a in range(n)] for r in range(n)]
        acc = np.zeros(P)
        for a in range(n):
            for b in range(n):
                R = np.stack([np.broadcast_to(dM[0][a], (P, N)), np.broadcast_to(dM[b][1], (P, N))] + rows, axis=1)[:, :, keep]
                acc += -0.5 * Minv[:, a, b] * np.linalg.det(R)
        # Omega = i^{2} e^{-P} U^{-H-1/2} (psibar1 psibar2 - A12) ^ prod psi = e^{-P} U^{-H-1/2} (A12 - psibar1 psibar2) ^ prod psi
        if kappa is not None:
            w, _, _ = self.solve(T, np.asarray(kappa, dtype=float))
            Pq = np.einsum('pe,pek,pek->p', T, w, w)
            pb = [C[r][None, :] * w[:, :, 0] for r in range(n)]
            R = np.stack(pb + rows, axis=1)[:, :, keep]
            acc = acc - np.linalg.det(R)
            pref = pref * np.exp(-Pq)
        return pref * acc, U

    def density(self, T, H, Tt, lam=None, kappa=None, ins=None):
        """D(t) with Omega = D iota_E vol (uses the last edge)."""
        c, U = self.top_coeff(T, H, Tt, lam, kappa, ins, drop=self.N - 1)
        return (-1) ** (self.N - 1) * c / T[:, self.N - 1]


def de_halfline(h, vmax):
    """nodes/weights for int_0^inf g(u) du, u = exp(pi/2 sinh v)."""
    v = np.arange(-vmax, vmax + h / 2, h)
    u = np.exp(np.pi / 2 * np.sinh(v))
    w = h * u * np.pi / 2 * np.cosh(v)
    return u, w


def de_interval(h, vmax, a, b):
    """tanh-sinh nodes/weights on [a,b]."""
    v = np.arange(-vmax, vmax + h / 2, h)
    s = np.tanh(np.pi / 2 * np.sinh(v))
    x = (a + b) / 2 + (b - a) / 2 * s
    w = h * (b - a) / 2 * np.pi / 2 * np.cosh(v) / np.cosh(np.pi / 2 * np.sinh(v)) ** 2
    m = (x > a) & (x < b)
    return x[m], w[m]


def product_sum(f, nodes, weights, chunk=300000):
    """sum over the product grid of f(X) * prod w; nodes/weights lists per dimension."""
    dims = [len(x) for x in nodes]
    tot = int(np.prod(dims))
    s = 0.0
    for start in range(0, tot, chunk):
        idx = np.arange(start, min(tot, start + chunk))
        cols, wts = [], np.ones(len(idx))
        for d, (x, w) in enumerate(zip(nodes, weights)):
            k = idx % dims[d]
            idx = idx // dims[d]
            cols.append(x[k])
            wts = wts * w[k]
        X = np.stack(cols, axis=1)
        s += float(np.sum(f(X) * wts))
    return s


def projective(fD, N, h=0.15, vmax=3.6):
    """int_{RP^{N-1}_{>0}} D iota_E vol = int_{(0,inf)^{N-1}} D(t, t_{N-1}=1) dt."""
    u, w = de_halfline(h, vmax)

    def g(X):
        T = np.concatenate([X, np.ones((X.shape[0], 1))], axis=1)
        return fD(T)
    return product_sum(g, [u] * (N - 1), [w] * (N - 1))
