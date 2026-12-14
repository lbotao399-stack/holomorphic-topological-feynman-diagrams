r"""Position-space fiber integral of heat-kernel propagator forms.  No htk import.

Graph: vertices 0..nv-1, edges[e] = (e0, e1), B[e][v] = delta(v,e0) - delta(v,e1).
Directions a = 0..D-1, each ('real', fixed, source) or ('hol', fixed, source); fixed: {v: X_v},
hol: X_v = (z_v, zbar_v); real: X_v = u_v.  Integrated set I_a = V \ F_a.

Propagator on edge e (Schwinger time t_e), X_e = X_{e0} - X_{e1}:
    P_e = t_e^{-(H+T/2)} exp(-sum_a |X^a_e|^2/t_e) theta^0_e ^ ... ^ theta^{D-1}_e,
    theta^a_e = dX^a_e - (X^a_e/t_e) dt_e      (hol: X = zbar slot; real: X = u).
Sources: exp(sum_{v in I} (lam_v z_v + mu_v zbar_v)) (hol; mu optional 4th entry of a direction),
         exp(2i sum_{v in I} kappa_v u_v) (real).
Fiber integral: normalized Lebesgue measure (int e^{-|z|^2} = int e^{-u^2} = 1) on the integrated
coordinates, oriented by [prod_{v in I_0} dX^0_v] ... [prod_{v in I_{D-1}} dX^{D-1}_v].

exact route  fiber_exact     : sequential one-vertex Gaussian elimination, edge-space Isserlis
                               (hafnians), wedge expansion with incidence minors det B[S^c, I].
float route  BulkFloat       : the same construction, vectorized, bulk graphs (F_a = {root}, X = 0).
"""
from fractions import Fraction as Fr
from itertools import combinations
from math import comb
import numpy as np


# ------------------------------------------------------------------ Gaussian rationals
class QI:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    @staticmethod
    def of(x):
        return x if isinstance(x, QI) else QI(x)

    def __add__(self, o):
        o = QI.of(o)
        return QI(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __sub__(self, o):
        return self + (-QI.of(o))

    def __rsub__(self, o):
        return QI.of(o) - self

    def __mul__(self, o):
        o = QI.of(o)
        return QI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = QI.of(o)
        d = o.re * o.re + o.im * o.im
        return QI((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def __eq__(self, o):
        o = QI.of(o)
        return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def __bool__(self):
        return bool(self.re) or bool(self.im)

    def __repr__(self):
        return "(%s%+si)" % (self.re, self.im) if self.im else str(self.re)


I_UNIT = QI(0, 1)


# ------------------------------------------------------------------ exact linear algebra
def fdet(A):
    A = [[QI.of(x) for x in row] for row in A]
    n = len(A)
    d = QI(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c]), None)
        if p is None:
            return QI(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d = d * A[c][c]
        for r in range(c + 1, n):
            if A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return d


def idet(A):
    """Integer determinant (Bareiss)."""
    A = [list(map(int, row)) for row in A]
    n = len(A)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            p = next((r for r in range(k + 1, n) if A[r][k]), None)
            if p is None:
                return 0
            A[k], A[p] = A[p], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def incidence(nv, edges):
    return [[(1 if v == a else 0) - (1 if v == b else 0) for v in range(nv)] for a, b in edges]


# ------------------------------------------------------------------ exterior algebra on bitmasks
def _sign_merge(ma, mb):
    """sign of dx_{ma} ^ dx_{mb} -> dx_{ma|mb} (each in increasing order)."""
    s, m = 0, mb
    while m:
        low = m & -m
        s += bin(ma & ~(low - 1) & ~low).count("1")
        m ^= low
    return -1 if s & 1 else 1


def wedge(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if ma & mb:
                continue
            k = ma | mb
            v = ca * cb
            if _sign_merge(ma, mb) < 0:
                v = -v
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def form_add(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


def hafnian(cov, idx):
    if not idx:
        return QI(1)
    first, rest = idx[0], idx[1:]
    tot = QI(0)
    for j, f in enumerate(rest):
        tot = tot + QI.of(cov[first][f]) * hafnian(cov, rest[:j] + rest[j + 1:])
    return tot


# ------------------------------------------------------------------ exact fiber integral
def _eliminate(kind, nv, edges, t, fixed, source, anti=None):
    """Sequential Gaussian elimination over the integrated vertices of one direction.
    Returns (mean current J[e] (QI), covariance Cov[e][f] (Fr, real directions), pivots, exponent c)
    with  fiber integral of exp(...) * g(J) = (prod pivots)^{-w} exp(c) E[g(J)]."""
    N = len(edges)
    I = [v for v in range(nv) if v not in fixed]
    Lam = [[Fr(0)] * nv for _ in range(nv)]
    for e, (a, b) in enumerate(edges):
        g = 1 / Fr(t[e])
        Lam[a][a] += g
        Lam[b][b] += g
        Lam[a][b] -= g
        Lam[b][a] -= g
    pos = {v: i for i, v in enumerate(I)}
    M = [[QI(Lam[v][w]) for w in I] for v in I]
    # affine forms: dict key -> coefficient; keys ('x', i) remaining variable, ('eta', k), 'c'
    if kind == "hol":
        zf = {v: QI.of(fixed[v][0]) for v in fixed}
        zbf = {v: QI.of(fixed[v][1]) for v in fixed}
        alpha = [QI.of(source.get(v, 0)) - sum((Lam[v][f] * zbf[f] for f in fixed), QI(0)) for v in I]
        anti = anti or {}
        beta = [QI.of(anti.get(v, 0)) - sum((zf[f] * Lam[f][v] for f in fixed), QI(0)) for v in I]
        c = -sum((zf[f] * Lam[f][g] * zbf[g] for f in fixed for g in fixed), QI(0))
        Xv = {v: ({('x', pos[v]): QI(1)} if v in pos else {'c': zbf[v]}) for v in range(nv)}
    else:
        uf = {v: QI.of(fixed[v]) for v in fixed}
        bvec = [I_UNIT * QI.of(source.get(v, 0)) - sum((Lam[v][f] * uf[f] for f in fixed), QI(0)) for v in I]
        c = -sum((uf[f] * Lam[f][g] * uf[g] for f in fixed for g in fixed), QI(0))
        Xv = {v: ({('x', pos[v]): QI(1)} if v in pos else {'c': uf[v]}) for v in range(nv)}
    J = []
    for e, (a, b) in enumerate(edges):
        f = {}
        for k, val in Xv[a].items():
            f[k] = f.get(k, QI(0)) + val / Fr(t[e])
        for k, val in Xv[b].items():
            f[k] = f.get(k, QI(0)) - val / Fr(t[e])
        J.append(f)
    pivots = []
    alive = list(range(len(I)))
    for k in range(len(I)):
        alive.remove(k)
        Mkk = M[k][k]
        pivots.append(Mkk.re)
        if kind == "hol":
            # zbar_k -> (alpha_k - sum_j M_kj zbar_j)/M_kk
            sub = {('x', j): -M[k][j] / Mkk for j in alive}
            sub['c'] = alpha[k] / Mkk
            c = c + alpha[k] * beta[k] / Mkk
            na = [alpha[i] - alpha[k] * M[i][k] / Mkk for i in range(len(I))]
            nb = [beta[j] - beta[k] * M[k][j] / Mkk for j in range(len(I))]
            alpha, beta = na, nb
        else:
            # u_k -> (b_k - sum_j M_kj u_j)/M_kk + eta_k,  Var eta_k = 1/(2 M_kk)
            sub = {('x', j): -M[k][j] / Mkk for j in alive}
            sub['c'] = bvec[k] / Mkk
            sub[('eta', k)] = QI(1)
            c = c + bvec[k] * bvec[k] / Mkk
            bvec = [bvec[j] - M[j][k] * bvec[k] / Mkk for j in range(len(I))]
        M = [[M[i][j] - M[i][k] * M[k][j] / Mkk for j in range(len(I))] for i in range(len(I))]
        for f in J:
            if ('x', k) in f:
                coef = f.pop(('x', k))
                for kk, val in sub.items():
                    f[kk] = f.get(kk, QI(0)) + coef * val
    mean = [f.get('c', QI(0)) for f in J]
    cov = None
    if kind == "real":
        cov = [[sum(((J[e].get(('eta', k), QI(0)) * J[f].get(('eta', k), QI(0))).re / (2 * pivots[k])
                     for k in range(len(I))), Fr(0)) for f in range(N)] for e in range(N)]
        assert all(not J[e].get(('eta', k), QI(0)).im for e in range(N) for k in range(len(I)))
    return mean, cov, pivots, c


def fiber_exact(nv, edges, t, dirs, spectators=True):
    """Fiber integral of prod_e P_e * sources over the integrated coordinates.
    dirs: list of (kind, fixed, source).  Generators: dt_e -> bit e; dX^a_f (f in F_a, vertex order)
    -> bits N, N+1, ... in direction order.  Returns dict with
      'form'   : {bitmask: QI}  (coefficient of [prod dX_I] ^ form),
      'U'      : [prod_e t_e * prod pivots_a] per direction (= U_a),
      'weights': [1 (hol) or 1/2 (real)] per direction,
      'expo'   : QI  (total exponent; the integral carries exp(expo)),
      'm'      : [N - |I_a|].
    spectators=False sets dX_F = 0 (fixed positions as parameters only)."""
    N = len(edges)
    B = incidence(nv, edges)
    D = len(dirs)
    bit = N
    xis, Us, ws, expo, ms, Isz = [], [], [], QI(0), [], []
    for dspec in dirs:
        kind, fixed, source = dspec[:3]
        anti = dspec[3] if len(dspec) > 3 else None
        I = [v for v in range(nv) if v not in fixed]
        F = [v for v in range(nv) if v in fixed]
        fbit = {f: bit + j for j, f in enumerate(F)}
        bit += len(F)
        mean, cov, piv, c = _eliminate(kind, nv, edges, t, fixed, source, anti)
        expo = expo + c
        U = Fr(1)
        for x in t:
            U *= Fr(x)
        for p in piv:
            U *= p
        Us.append(U)
        ws.append(Fr(1) if kind == "hol" else Fr(1, 2))
        m = N - len(I)
        ms.append(m)
        Isz.append(len(I))
        # mean one-forms c_e = sum_f B_ef dX_f - Jbar_e dt_e
        ce = []
        for e in range(N):
            f1 = {1 << e: -mean[e]}
            for f in F:
                if B[e][f] and spectators:
                    f1[1 << fbit[f]] = QI(B[e][f])
            ce.append({k: v for k, v in f1.items() if v})
        xi = {}
        for S in combinations(range(N), m):
            Sc = [e for e in range(N) if e not in S]
            d = idet([[B[e][v] for v in I] for e in Sc]) if I else 1
            if not d:
                continue
            sg = sum(1 for e in S for f in Sc if f > e)
            d = -d if sg & 1 else d
            # E[ wedge_{e in S} (c_e - dJ_e dt_e) ] = sum_{P even} haf(Cov_P) wedge(e in P ? dt_e : c_e)
            Ps = [()] if kind == "hol" else [P for r in range(0, m + 1, 2) for P in combinations(S, r)]
            for P in Ps:
                h = hafnian(cov, list(P)) if P else QI(1)
                if not h:
                    continue
                fm = {0: QI(1)}
                for e in S:
                    fm = wedge(fm, {1 << e: QI(1)} if e in P else ce[e])
                    if not fm:
                        break
                xi = form_add(xi, fm, h * d)
        xis.append(xi)
    sign = comb(N, 2) * comb(D, 2) + sum(ms[a] * Isz[b] for a in range(D) for b in range(a + 1, D))
    form = {0: QI(-1 if sign & 1 else 1)}
    for xi in xis:
        form = wedge(form, xi)
    return dict(form=form, U=Us, weights=ws, expo=expo, m=ms, I=Isz)


def bulk_dirs(nv, H, T, lam=None, kappa=None):
    """Bulk directions: root nv-1 fixed at 0; reals first, then holomorphic.
    lam[v][i], kappa[v][mu] on non-root vertices v < nv-1."""
    root = nv - 1
    dirs = []
    for mu in range(T):
        src = {v: Fr(kappa[v][mu]) for v in range(nv - 1)} if kappa is not None else {}
        dirs.append(("real", {root: Fr(0)}, src))
    for i in range(H):
        dirs.append(("hol", {root: (Fr(0), Fr(0))}, {v: Fr(lam[v][i]) for v in range(nv - 1)}))
    return dirs


def bulk_density_exact(nv, edges, t, H, T, lam=None, kappa=None, e0=None):
    """Position-space density in bulk: fiber integral = D_pos(t) iota_E dt_0..dt_{N-1} on the dt part.
    Returns (coefficient c (QI), U, power p, exponent) with D_pos = c * U^{-p} * exp(expo), p in Z/2."""
    N = len(edges)
    e0 = N - 1 if e0 is None else e0
    out = fiber_exact(nv, edges, t, bulk_dirs(nv, H, T, lam, kappa), spectators=False)
    assert len(set(out["U"])) == 1
    top = ((1 << N) - 1) ^ (1 << e0)
    full = (1 << N) - 1
    dt = {k: v for k, v in out["form"].items() if k < (1 << N)}
    assert all(bin(k).count("1") == N - 1 for k in dt), "bulk dt-form has wrong degree"
    vals = []
    for e in range(N):
        v = dt.get(full ^ (1 << e), QI(0)) / Fr(t[e])
        vals.append(-v if e & 1 else v)
    assert all(v == vals[0] for v in vals), "fiber integral is not basic (iota_E)"
    return vals[e0], out["U"][0], Fr(H) + Fr(T, 2), out["expo"]


# ------------------------------------------------------------------ float route (bulk)
class BulkFloat:
    """Vectorized position-space density for a bulk graph, root nv-1 at 0, directions reals then hol.
    density(t) returns the real coefficient of i^{nT} of D_pos(t), D_pos iota_E vol = fiber integral."""

    def __init__(self, nv, edges, H, T, lam=None, kappa=None, e0=None):
        self.nv, self.edges, self.H, self.T = nv, list(edges), H, T
        N = len(edges)
        self.N = N
        n = N - nv + 1
        self.n = n
        D = H + T
        assert n * D == N - 1, "degree count fails"
        self.e0 = N - 1 if e0 is None else e0
        B = np.array(incidence(nv, edges), dtype=float)[:, :nv - 1]
        self.B = B
        self.lam = np.array([[float(Fr(x)) for x in row] for row in lam], dtype=float) if H else np.zeros((nv - 1, 0))
        self.kap = np.array([[float(Fr(x)) for x in row] for row in kappa], dtype=float) if (T and kappa is not None) else np.zeros((nv - 1, T))
        R = [e for e in range(N) if e != self.e0]
        self.R = R
        pos = {e: i for i, e in enumerate(R)}
        Bi = [[int(x) for x in row] for row in incidence(nv, edges)]
        subsets, coeffs = [], []
        for S in combinations(R, n):
            Sc = [e for e in range(N) if e not in S]
            d = idet([[Bi[e][v] for v in range(nv - 1)] for e in Sc])
            if not d:
                continue
            sg = sum(1 for e in S for f in Sc if f > e)
            subsets.append(S)
            coeffs.append(-d if sg & 1 else d)
        self.subsets = subsets
        self.sd = np.array(coeffs, dtype=float)
        self.Smask = [sum(1 << pos[e] for e in S) for S in subsets]
        # DP transitions per level
        levels = []
        states = {0: 0}
        for a in range(D):
            new, trans = {}, []
            for mask, si in states.items():
                for k, sm in enumerate(self.Smask):
                    if mask & sm:
                        continue
                    nm = mask | sm
                    if nm not in new:
                        new[nm] = len(new)
                    trans.append((si, k, new[nm], _sign_merge(mask, sm)))
            levels.append((len(new), np.array(trans, dtype=np.int64).reshape(-1, 4)))
            states = new
        assert list(states) == [(1 << (N - 1)) - 1]
        self.levels = levels
        sgn = comb(N, 2) * comb(D, 2) + n * (nv - 1) * comb(D, 2) + n * T  # (-i)^{nT} -> (-1)^{nT} i^{nT}
        sgn += self.e0                                                      # (-1)^{e0} / t_{e0}
        self.global_sign = -1.0 if sgn & 1 else 1.0

    def density(self, t, chunk=4000):
        t = np.asarray(t, dtype=float)
        out = np.empty(t.shape[0])
        for s in range(0, t.shape[0], chunk):
            out[s:s + chunk] = self._density(t[s:s + chunk])
        return out

    def _density(self, t):
        P = t.shape[0]
        N, n, H, T = self.N, self.n, self.H, self.T
        g = 1.0 / t
        B = self.B
        Lam = np.einsum('ev,pe,ew->pvw', B, g, B)
        Linv = np.linalg.inv(Lam)
        sign, logdet = np.linalg.slogdet(Lam)
        U = np.exp(logdet + np.log(t).sum(axis=1))
        coef = []
        if T:
            BL = np.einsum('ev,pvw->pew', B, Linv)
            cov = 0.5 * g[:, :, None] * g[:, None, :] * np.einsum('pew,fw->pef', BL, B)
            wb = g[:, :, None] * np.einsum('pew,wm->pem', BL, self.kap)
            Pf = np.einsum('vm,pvw,wm->p', self.kap, Linv, self.kap)
            for mu in range(T):
                cols = []
                for S in self.subsets:
                    if n == 1:
                        val = wb[:, S[0], mu]
                    elif n == 2:
                        e, f = S
                        val = wb[:, e, mu] * wb[:, f, mu] - cov[:, e, f]
                    else:
                        raise NotImplementedError
                    cols.append(val)
                coef.append(np.stack(cols, axis=1) * self.sd)
        else:
            Pf = np.zeros(P)
        if H:
            y = g[:, :, None] * np.einsum('ev,pvw,wi->pei', B, Linv, self.lam)
            for i in range(H):
                cols = []
                for S in self.subsets:
                    val = np.ones(P)
                    for e in S:
                        val = val * (-y[:, e, i])
                    cols.append(val)
                coef.append(np.stack(cols, axis=1) * self.sd)
        old = np.ones((P, 1))
        for a, (nstates, trans) in enumerate(self.levels):
            new = np.zeros((P, nstates))
            for c0 in range(0, len(trans), 3000):
                tr = trans[c0:c0 + 3000]
                vals = old[:, tr[:, 0]] * coef[a][:, tr[:, 1]] * tr[:, 3]
                np.add.at(new.T, tr[:, 2], vals.T)
            old = new
        top = old[:, 0]
        return self.global_sign * top * U ** (-(H + 0.5 * T)) * np.exp(-Pf) / t[:, self.e0]
