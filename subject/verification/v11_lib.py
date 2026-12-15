"""v11 library (own code; imports vlib, v10_lib only).
QI: exact Gaussian rationals.  Forms: dict {bitmask: coefficient}, coefficients exact (Fraction/QI) or numpy arrays
(vectorised over points).  mixed_terms: own implementation of eq:mixed (def:fixed, def:bdry, def:mixed) per sigma;
lhs_mixed: direct quadrature of int_{X_b} Xi (hol: d^2z/pi, real: du/sqrt(pi), half-lines for boundary directions)."""
import itertools
import math
import os
import sys
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


# ------------------------------------------------------------------ Gaussian rationals
class QI:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = Fr(re)
        self.im = Fr(im)

    @staticmethod
    def c(x):
        return x if isinstance(x, QI) else QI(x, 0)

    def __add__(self, o):
        o = QI.c(o)
        return QI(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __sub__(self, o):
        o = QI.c(o)
        return QI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return QI.c(o) - self

    def __mul__(self, o):
        if isinstance(o, np.ndarray):
            return NotImplemented
        o = QI.c(o)
        return QI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def inv(self):
        d = self.re * self.re + self.im * self.im
        return QI(self.re / d, -self.im / d)

    def __truediv__(self, o):
        return self * QI.c(o).inv()

    def __rtruediv__(self, o):
        return QI.c(o) * self.inv()

    def __eq__(self, o):
        if isinstance(o, (int, Fr, QI)):
            o = QI.c(o)
            return self.re == o.re and self.im == o.im
        return NotImplemented

    def __ne__(self, o):
        r = self.__eq__(o)
        return r if r is NotImplemented else not r

    def __hash__(self):
        return hash((self.re, self.im))

    def __complex__(self):
        return complex(float(self.re), float(self.im))

    def __abs__(self):
        return abs(complex(self))

    def __repr__(self):
        return "QI(%s,%s)" % (self.re, self.im)


I1 = QI(0, 1)


def is_arr(v):
    return isinstance(v, np.ndarray)


def nz(v):
    if is_arr(v):
        return True
    return v != 0


# ------------------------------------------------------------------ forms
def popc(x):
    return bin(x).count("1")


def wsign(ka, kb):
    s = 0
    x = kb
    while x:
        low = x & -x
        j = low.bit_length() - 1
        s += popc(ka >> (j + 1))
        x ^= low
    return -1 if s & 1 else 1


def fw(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if ka & kb:
                continue
            v = va * vb
            if wsign(ka, kb) < 0:
                v = -v
            k = ka | kb
            out[k] = out[k] + v if k in out else v
    return {k: v for k, v in out.items() if nz(v)}


def fa(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        vv = v if s == 1 else -v
        out[k] = out[k] + vv if k in out else vv
    return {k: v for k, v in out.items() if nz(v)}


def fs(a, c):
    return {k: c * v for k, v in a.items() if nz(c * v)}


def fpf(A, idx=None, memo=None):
    if idx is None:
        idx = tuple(range(len(A)))
        memo = {}
    if len(idx) == 0:
        return {0: 1}
    if len(idx) % 2:
        return {}
    if idx in memo:
        return memo[idx]
    out = {}
    for p in range(1, len(idx)):
        rest = idx[1:p] + idx[p + 1:]
        out = fa(out, fw(A[idx[0]][idx[p]], fpf(A, rest, memo)), 1 if p % 2 == 1 else -1)
    memo[idx] = out
    return out


# ------------------------------------------------------------------ small linear algebra without pivoting (SPD / arrays)
def gj_inv_det(A):
    """inverse and determinant by Gauss-Jordan without pivoting (A positive definite; entries scalars or arrays)."""
    n = len(A)
    if n == 0:
        return [], 1
    M = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    d = 1
    for c in range(n):
        piv = M[c][c]
        d = d * piv
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M], d


def nullspace_int(Mrows, ncols):
    """integer basis of {x : Mrows x = 0} (Mrows integer lists), exact (Fraction RREF)."""
    R = [[Fr(x) for x in row] for row in Mrows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(R)) if R[i][c] != 0), None)
        if p is None:
            continue
        R[r], R[p] = R[p], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        piv.append(c)
        r += 1
        if r == len(R):
            break
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fcol in free:
        x = [Fr(0)] * ncols
        x[fcol] = Fr(1)
        for i, pc in enumerate(piv):
            x[pc] = -R[i][fcol]
        den = 1
        for v in x:
            den = den * v.denominator // math.gcd(den, v.denominator)
        basis.append([int(v * den) for v in x])
    return basis


def det_exact(A):
    n = len(A)
    if n == 0:
        return Fr(1)
    A = [[Fr(x) for x in r] for r in A]
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return d


# ------------------------------------------------------------------ eq:mixed
def gen_layout(N, dirs):
    """bits: dt_e -> e; dX^a_f(j) -> N + offset."""
    lab = {}
    for e in range(N):
        lab[("t", e)] = e
    k = N
    for a, d in enumerate(dirs):
        for j in range(len(d["Vf"])):
            lab[("X", a, j)] = k
            k += 1
    return lab


def _zero_like(x):
    return x * 0


def floatify(d):
    out = dict(d)
    for k in ("lam", "mu", "kappa"):
        if k in d:
            out[k] = {v: float(x) for v, x in d[k].items()}
    for k in ("zf", "zbf", "uf"):
        if k in d:
            out[k] = [float(x) for x in d[k]]
    return out


def direction_terms(nv, edges, t, d, a, lab, exact=True):
    """per sigma^a: dict(U, w, Phi, Jbar, G, eps, weta, sig) for direction a."""
    N = len(edges)
    if not exact:
        d = floatify(d)
    Vf = list(d["Vf"])
    Vb = [v for v in range(nv) if v not in Vf]
    hol = d["kind"] == "hol"
    sigs = list(itertools.product([1, -1], repeat=N)) if d.get("bdry") else [tuple([1] * N)]
    one = Fr(1) if exact else 1.0
    out = []
    for sig in sigs:
        Bs = [[0] * nv for _ in range(N)]
        for e, (p, q) in enumerate(edges):
            Bs[e][p] += 1
            Bs[e][q] -= sig[e]
        Bb = [[Bs[e][v] for v in Vb] for e in range(N)]
        Bf = [[Bs[e][v] for v in Vf] for e in range(N)]
        nb, nf = len(Vb), len(Vf)
        # rank / Sigma: A = Bb^T t^-1 Bb positive definite <=> Bb full column rank
        BtB = [[sum(Bb[e][i] * Bb[e][j] for e in range(N)) for j in range(nb)] for i in range(nb)]
        dBtB = det_exact(BtB)
        if dBtB == 0:
            continue
        tinv = [one / x for x in t]
        A = [[sum(Bb[e][i] * tinv[e] * Bb[e][j] for e in range(N)) for j in range(nb)] for i in range(nb)]
        Ai, detA = gj_inv_det(A)
        Lbf = [[sum(Bb[e][i] * tinv[e] * Bf[e][j] for e in range(N)) for j in range(nf)] for i in range(nb)]
        Lff = [[sum(Bf[e][i] * tinv[e] * Bf[e][j] for e in range(N)) for j in range(nf)] for i in range(nf)]
        E = [[-sum(Ai[i][k] * Lbf[k][j] for k in range(nb)) for j in range(nf)] for i in range(nb)]
        S = [[Lff[i][j] - sum(Lbf[k][i] * Ai[k][l] * Lbf[l][j] for k in range(nb) for l in range(nb)) for j in range(nf)]
             for i in range(nf)]
        C = nullspace_int([[Bb[e][i] for e in range(N)] for i in range(nb)], N)
        m = N - nb
        assert len(C) == m
        Gm = [[Bb[e][i] for e in range(N)] for i in range(nb)] + C
        eps = dBtB / det_exact(Gm)
        prodt = one
        for x in t:
            prodt = prodt * x
        U = prodt * detA
        if hol:
            sg = [d["lam"][v] for v in Vb]
            Xf = list(d["zbf"])
            Zf = list(d["zf"])
        else:
            sg = [I1 * d["kappa"][v] if exact else 1j * d["kappa"][v] for v in Vb]
            Xf = list(d["uf"])
        Aisg = [sum(Ai[i][k] * sg[k] for k in range(nb)) for i in range(nb)]
        EX = [sum(E[i][j] * Xf[j] for j in range(nf)) for i in range(nb)]
        Jbar = [tinv[e] * (sum(Bb[e][i] * Aisg[i] for i in range(nb)) + sum(Bf[e][j] * Xf[j] for j in range(nf)) +
                           sum(Bb[e][i] * EX[i] for i in range(nb))) for e in range(N)]
        if hol:
            lam = sg
            mu = [d["mu"][v] for v in Vb]
            Phi = (-sum(Zf[i] * S[i][j] * Xf[j] for i in range(nf) for j in range(nf)) +
                   sum(lam[i] * E[i][j] * Zf[j] for i in range(nb) for j in range(nf)) +
                   sum(mu[i] * Aisg[i] for i in range(nb)) + sum(mu[i] * EX[i] for i in range(nb)))
        else:
            kap = [d["kappa"][v] for v in Vb]
            Phi = (-sum(Xf[i] * S[i][j] * Xf[j] for i in range(nf) for j in range(nf)) +
                   (I1 * 2 if exact else 2j) * sum(kap[i] * EX[i] for i in range(nb)) -
                   sum(kap[i] * Ai[i][k] * kap[k] for i in range(nb) for k in range(nb)))
        psibar = []
        for r in range(m):
            f = {}
            for e in range(N):
                if C[r][e] == 0:
                    continue
                k = 1 << lab[("t", e)]
                f[k] = f.get(k, 0) - C[r][e] * Jbar[e]
                for j in range(nf):
                    if Bf[e][j] != 0:
                        kk = 1 << lab[("X", a, j)]
                        f[kk] = f.get(kk, 0) + C[r][e] * Bf[e][j]
            psibar.append({k: v for k, v in f.items() if nz(v)})
        if hol or m == 0:
            G = {0: one}
            for r in range(m):
                G = fw(G, psibar[r])
        else:
            M = [[sum(C[r][e] * t[e] * C[s][e] for e in range(N)) for s in range(m)] for r in range(m)]
            Mi, detM = gj_inv_det(M)
            dM = [[{1 << lab[("t", e)]: C[r][e] * C[s][e] for e in range(N) if C[r][e] * C[s][e] != 0}
                   for s in range(m)] for r in range(m)]
            half = Fr(1, 2) if exact else 0.5
            Acurv = [[{} for _ in range(m)] for _ in range(m)]
            for r in range(m):
                for s in range(m):
                    acc = {}
                    for x in range(m):
                        for y in range(m):
                            acc = fa(acc, fw(fs(dM[r][x], Mi[x][y]), dM[y][s]))
                    Acurv[r][s] = fs(acc, -half)
            G = {}
            for sz in range(0, m + 1, 2):
                for Ssub in itertools.combinations(range(m), sz):
                    Ss = set(Ssub)
                    order = list(Ssub) + [r for r in range(m) if r not in Ss]
                    inv_ = sum(1 for i in range(m) for j in range(i + 1, m) if order[i] > order[j])
                    pf = fpf([[Acurv[x][y] for y in Ssub] for x in Ssub]) if sz else {0: one}
                    rest = {0: one}
                    for r in range(m):
                        if r not in Ss:
                            rest = fw(rest, psibar[r])
                    G = fa(G, fw(pf, rest), (-1) ** inv_)
        weta = 1
        if d.get("bdry"):
            for e in range(N):
                if sig[e] == -1:
                    weta *= d["eta"][e]
        out.append(dict(U=U, w=Fr(1) if hol else Fr(1, 2), Phi=Phi, Jbar=Jbar, G=G, eps=eps, weta=weta, sig=sig,
                        m=m, nb=nb, detM=(None if (hol or m == 0) else detM)))
    return out


def mixed_terms(nv, edges, t, dirs, exact=True):
    """list of combined sigma terms: (coef_form, Ureal_list, Uhol_list, Phi_total); Omega^mix = sum_terms
    form * prod Uhol^-1 * prod Ureal^-1/2 * e^Phi.  coef_form includes 2^-k w_eta varsigma words."""
    N, D = len(edges), len(dirs)
    lab = gen_layout(N, dirs)
    per = [direction_terms(nv, edges, t, d, a, lab, exact) for a, d in enumerate(dirs)]
    nbs = [nv - len(d["Vf"]) for d in dirs]
    ms = [N - nb for nb in nbs]
    k = sum(nbs[a] for a in range(D) if dirs[a].get("bdry"))
    sgn0 = (-1) ** (math.comb(N, 2) * math.comb(D, 2) + sum(ms[a] * nbs[ap] for a in range(D) for ap in range(a + 1, D)))
    terms = []
    for combo in itertools.product(*per):
        coef = Fr(sgn0, 2 ** k)
        form = {0: Fr(1) if exact else 1.0}
        Ur, Uh, Phi = [], [], 0
        for a, (d, x) in enumerate(zip(dirs, combo)):
            coef = coef * x["weta"] * x["eps"]
            if d["kind"] == "hol":
                Uh.append(x["U"])
                for e, me in enumerate(d.get("words", [0] * N)):
                    for _ in range(me):
                        coef = coef * x["Jbar"][e]
            else:
                Ur.append(x["U"])
            Phi = Phi + x["Phi"]
            form = fw(form, x["G"])
        terms.append((fs(form, coef), Ur, Uh, Phi))
    return terms, lab


def mixed_numeric(nv, edges, t, dirs):
    """Omega^mix as {bitmask: complex} (t floats) or arrays (t numpy arrays)."""
    terms, lab = mixed_terms(nv, edges, t, dirs, exact=False)
    out = {}
    for form, Ur, Uh, Phi in terms:
        sc = np.exp(Phi) if is_arr(Phi) or isinstance(Phi, complex) else np.exp(complex(Phi))
        for u in Ur:
            sc = sc * u ** -0.5
        for u in Uh:
            sc = sc / u
        out = fa(out, fs(form, sc))
    return out, lab


# ------------------------------------------------------------------ exact grouping: sqrt(r) e^Phi classes
def squarefree_split(n):
    """n positive integer -> (s, r), n = s^2 r, r squarefree."""
    import sympy
    s, r = 1, 1
    for p, e in sympy.factorint(n).items():
        s *= p ** (e // 2)
        if e % 2:
            r *= p
    return s, r


def mixed_exact_grouped(nv, edges, t, dirs):
    """Omega^mix = sum_{(r, Phi)} sqrt(r) e^Phi F_{r,Phi}, F exact (QI) forms; returns dict (r, Phi) -> F."""
    terms, lab = mixed_terms(nv, edges, t, dirs, exact=True)
    groups = {}
    for form, Ur, Uh, Phi in terms:
        X = Fr(1)
        for u in Ur:
            X *= Fr(u)
        sc = Fr(1)
        for u in Uh:
            sc /= Fr(u)
        # X^{-1/2} = sqrt(q/p) = sqrt(p q)/p
        p, q = X.numerator, X.denominator
        s, r = squarefree_split(p * q)
        sc *= Fr(s, p)
        key = (r, QI.c(Phi))
        groups[key] = fa(groups.get(key, {}), fs(form, sc))
    return {k: v for k, v in groups.items() if v}, lab


# ------------------------------------------------------------------ LHS: direct quadrature of int_{X_b} Xi
def lhs_mixed(nv, edges, t, dirs, nodes=30, box=6.0, chunk=60000):
    """{bitmask of non-bulk generators (layout gen_layout): value}.  hol bulk vertex: z = x + i y on [-box,box]^2,
    measure d^2z/pi; real: [-box,box] or [0,box] (boundary), measure du/sqrt(pi)."""
    N, D = len(edges), len(dirs)
    lab = gen_layout(N, dirs)
    Vb = [[v for v in range(nv) if v not in d["Vf"]] for d in dirs]
    bulk = [(a, v) for a in range(D) for v in Vb[a]]
    nb = len(bulk)
    rest_bits = sorted(lab.values())
    ncol = nb + len(rest_bits)
    deg = D * N - nb
    subsets = list(itertools.combinations(range(len(rest_bits)), deg))
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    axes = []                                    # per real coordinate
    coords = []                                  # (a, v, part) part 're','im','u'
    for a, v in bulk:
        d = dirs[a]
        if d["kind"] == "hol":
            for part in ("re", "im"):
                axes.append((xg * box, wg * box * math.pi ** -0.5))
                coords.append((a, v, part))
        elif d.get("bdry"):
            axes.append(((xg + 1) / 2 * box, wg / 2 * box * math.pi ** -0.5))
            coords.append((a, v, "u"))
        else:
            axes.append((xg * box, wg * box * math.pi ** -0.5))
            coords.append((a, v, "u"))
    ndim = len(axes)
    npts = nodes ** ndim
    acc = np.zeros(len(subsets), dtype=complex)
    tt = np.asarray([float(x) for x in t])
    for start in range(0, npts, chunk):
        idx = np.arange(start, min(npts, start + chunk))
        P = len(idx)
        Xc = np.zeros((P, ndim))
        W = np.ones(P, dtype=complex)
        rr = idx.copy()
        for k in range(ndim):
            j = rr % nodes
            rr //= nodes
            Xc[:, k] = axes[k][0][j]
            W *= axes[k][1][j]
        val = []                                  # per direction: (z, zbar) or u arrays per vertex
        for a, d in enumerate(dirs):
            if d["kind"] == "hol":
                z = np.zeros((P, nv), dtype=complex)
                zb = np.zeros((P, nv), dtype=complex)
                for j, v in enumerate(d["Vf"]):
                    z[:, v] = complex(d["zf"][j])
                    zb[:, v] = complex(d["zbf"][j])
                val.append([z, zb])
            else:
                u = np.zeros((P, nv))
                for j, v in enumerate(d["Vf"]):
                    u[:, v] = float(d["uf"][j])
                val.append([u])
        for k, (a, v, part) in enumerate(coords):
            if part == "re":
                val[a][0][:, v] += Xc[:, k]
                val[a][1][:, v] += Xc[:, k]
            elif part == "im":
                val[a][0][:, v] += 1j * Xc[:, k]
                val[a][1][:, v] -= 1j * Xc[:, k]
            else:
                val[a][0][:, v] = Xc[:, k]
        # sources
        for a, d in enumerate(dirs):
            if d["kind"] == "hol":
                z, zb = val[a]
                for v in Vb[a]:
                    W *= np.exp(complex(d["lam"][v]) * z[:, v] + complex(d["mu"][v]) * zb[:, v])
            else:
                u = val[a][0]
                for v in Vb[a]:
                    kap = float(d["kappa"][v])
                    if d.get("bdry"):
                        outdeg = sum(1 for e in edges if e[0] == v)
                        chi = (-1) ** outdeg * np.prod([d["eta"][e] for e in range(N) if v in edges[e]])
                        W *= 0.5 * (np.exp(2j * kap * u[:, v]) - chi * np.exp(-2j * kap * u[:, v]))
                    else:
                        W *= np.exp(2j * kap * u[:, v])
        Mx = np.zeros((P, D * N, ncol), dtype=complex)
        colb = {bv: i for i, bv in enumerate(bulk)}
        colr = {b: nb + i for i, b in enumerate(rest_bits)}
        for e, (p, q) in enumerate(edges):
            for a, d in enumerate(dirs):
                row = e * D + a
                if d["kind"] == "hol":
                    z, zb = val[a]
                    ze = z[:, p] - z[:, q]
                    zbe = zb[:, p] - zb[:, q]
                    wgt = np.exp(-ze * zbe / tt[e]) / tt[e]
                    for vv, c in ((p, 1.0), (q, -1.0)):
                        if vv in d["Vf"]:
                            col = colr[lab[("X", a, d["Vf"].index(vv))]]
                        else:
                            col = colb[(a, vv)]
                        Mx[:, row, col] += c * wgt
                    Mx[:, row, colr[lab[("t", e)]]] += -wgt * zbe / tt[e]
                    for _ in range(d.get("words", [0] * N)[e]):
                        W = W * (zbe / tt[e])
                else:
                    u = val[a][0]
                    signs = [1, -1] if d.get("bdry") else [1]
                    for s in signs:
                        x = u[:, p] - s * u[:, q]
                        wgt = tt[e] ** -0.5 * np.exp(-x * x / tt[e]) * (d["eta"][e] if s == -1 else 1.0)
                        for vv, c in ((p, 1.0), (q, -float(s))):
                            if vv in d["Vf"]:
                                col = colr[lab[("X", a, d["Vf"].index(vv))]]
                            else:
                                col = colb[(a, vv)]
                            Mx[:, row, col] += c * wgt
                        Mx[:, row, colr[lab[("t", e)]]] += -wgt * x / tt[e]
        for kk, Ssub in enumerate(subsets):
            cols = list(range(nb)) + [nb + i for i in Ssub]
            acc[kk] += np.sum(W * np.linalg.det(Mx[:, :, cols]))
    out = {}
    for kk, Ssub in enumerate(subsets):
        key = 0
        for i in Ssub:
            key |= 1 << rest_bits[i]
        out[key] = acc[kk]
    return out, lab


# ------------------------------------------------------------------ (MA), ranks
def rank_int(rows):
    if not rows:
        return 0
    R = [[Fr(x) for x in r] for r in rows]
    rk, ncol = 0, len(R[0])
    for c in range(ncol):
        p = next((i for i in range(rk, len(R)) if R[i][c] != 0), None)
        if p is None:
            continue
        R[rk], R[p] = R[p], R[rk]
        for i in range(len(R)):
            if i != rk and R[i][c] != 0:
                f = R[i][c] / R[rk][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[rk])]
        rk += 1
    return rk


def Bsig_b(nv, edges, Vf, sig):
    Vb = [v for v in range(nv) if v not in Vf]
    rows = []
    for e, (p, q) in enumerate(edges):
        r = [0] * len(Vb)
        if p in Vb:
            r[Vb.index(p)] += 1
        if q in Vb:
            r[Vb.index(q)] -= sig[e]
        rows.append(r)
    return rows


def sigma_sets(nv, edges, dirs):
    """per direction: list of sigma^a in Sigma (A^sigma > 0 <=> B^sigma_b full column rank)."""
    N = len(edges)
    out = []
    for d in dirs:
        sigs = list(itertools.product([1, -1], repeat=N)) if d.get("bdry") else [tuple([1] * N)]
        nb = nv - len(d["Vf"])
        out.append([s for s in sigs if rank_int(Bsig_b(nv, edges, d["Vf"], s)) == nb])
    return out


def ell_sig(nv, edges, Vf, sig, A):
    B = Bsig_b(nv, edges, Vf, sig)
    return len(A) - rank_int([B[e] for e in A])


def MA_holds(nv, edges, dirs):
    N = len(edges)
    if sum(N - (nv - len(d["Vf"])) for d in dirs) != N - 1:
        return False, "sum m_a != N-1"
    for combo in itertools.product(*sigma_sets(nv, edges, dirs)):
        for r in range(1, N):
            for A in itertools.combinations(range(N), r):
                s = sum(ell_sig(nv, edges, d["Vf"], combo[a], A) for a, d in enumerate(dirs))
                if s > r - 1:
                    return False, (combo, A, s)
    return True, None


# ------------------------------------------------------------------ face integrals (def:boundary orientation)
def log_panels(a, b, m, width):
    """GL nodes in s on [a,b] split into panels of at most `width`; returns t = e^s and weights for dt."""
    npan = max(1, int(math.ceil((b - a) / width - 1e-12)))
    x, w = np.polynomial.legendre.leggauss(m)
    S, W = [], []
    h = (b - a) / npan
    for k in range(npan):
        lo = a + k * h
        s = lo + (x + 1) / 2 * h
        S.append(s)
        W.append(w / 2 * h * np.exp(s))
    s = np.concatenate(S)
    return np.exp(s), np.concatenate(W)


def face_integral(omega_coef, N, t_face, lo, hi, m=8, width=math.log(4), chunk=50000):
    """sum_e (-1)^e int_{t_e = t_face, t_f in [lo,hi]} omega_e d^{N-1}t; omega_coef(e, tlist) -> array of the
    coefficient of dt_{I minus e} (increasing order)."""
    tn, wn = log_panels(math.log(lo), math.log(hi), m, width)
    K = len(tn)
    total = 0.0 + 0.0j
    npts = K ** (N - 1)
    for e in range(N):
        for start in range(0, npts, chunk):
            idx = np.arange(start, min(npts, start + chunk))
            tl, W = [], np.ones(len(idx))
            r = idx.copy()
            cols = []
            for k in range(N - 1):
                j = r % K
                r //= K
                cols.append(tn[j])
                W = W * wn[j]
            for f in range(N):
                if f == e:
                    tl.append(np.full(len(idx), float(t_face)))
                else:
                    tl.append(cols.pop(0))
            total += (-1) ** e * np.sum(W * omega_coef(e, tl))
    return total


def dt_coef(form, N, e):
    key = ((1 << N) - 1) ^ (1 << e)
    return form.get(key, 0.0)


# ------------------------------------------------------------------ exact grouping without factorisation
def _is_sq(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def mixed_exact_classes(nv, edges, t, dirs):
    """Omega^mix = sum_{(X_rep, Phi)} X_rep^{-1/2} e^Phi F; classes of X = prod_real U modulo rational squares
    (X ~ X' iff X X' is a square); returns dict (X_rep, Phi) -> F (exact), lab."""
    terms, lab = mixed_terms(nv, edges, t, dirs, exact=True)
    reps = []
    groups = {}
    for form, Ur, Uh, Phi in terms:
        X = Fr(1)
        for u in Ur:
            X *= Fr(u)
        sc = Fr(1)
        for u in Uh:
            sc /= Fr(u)
        rep = None
        for R in reps:
            P = X * R
            if _is_sq(P.numerator) and _is_sq(P.denominator):
                rep = R
                break
        if rep is None:
            reps.append(X)
            rep = X
        P = X * rep
        sc *= Fr(math.isqrt(P.numerator), math.isqrt(P.denominator)) / X      # X^{-1/2} = rep^{-1/2} sqrt(X rep)/X
        key = (rep, QI.c(Phi))
        groups[key] = fa(groups.get(key, {}), fs(form, sc))
    return {k: v for k, v in groups.items() if v}, lab


def rep_to_sqrt(rep):
    """rep^{-1/2} = c sqrt(r), r squarefree (rep small): returns (c, r)."""
    p, q = rep.numerator, rep.denominator
    s, r = squarefree_split(p * q)
    return Fr(s, p), r
