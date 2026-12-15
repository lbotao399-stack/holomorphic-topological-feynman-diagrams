"""T=1 bulk numerator by modular evaluation and interpolation (FAST.md section 2).

Identity (checked at runtime, sigma = +-1):
  linear-minor numerator P_{H'}(t) = sigma det[A; Z(t)],
  A   rows  C_e (x) b_e,        b_e = (C_e, y_e)       (N rows, constant)
  Z   rows  e_r (x) X(t)_{:,s}, X(t) = sum_e t_e b_e C_e^T, (r,s) != (n-1,n-1)   (D = n^2-1 rows)
T=1: H' = H+1, extra component = Gaussian edge flow xi_e ~ N(0, 1/(2 t_e)) (htk gaussian_minor):
  det[A(xi); Z(t;xi)] = det(A_P) det[L0(t) | sum_e xi_e Y_e(t)]                  (Schur on pivot block A_P)
  E_xi det[L0 | y_1..y_n] = vol(L0 ^ sum_pairings +- w^{ab} ^ w^{cd}),  w^{ab} = sum_e Y_ea ^ Y_eb / (2 t_e)
  (Y_ea ^ Y_eb / t_e is polynomial: the t-free parts of Y_ea, Y_eb are parallel.)
  vol(L0 ^ V) = det(G)^{-1} det(K V),  G L0 = [I; 0],  K = last n rows of G.
Numerator^{(0)} = (-1)^{H n^2} sigma det(A_P) E_xi det[...] / scale^{H n};  P = Numerator^{(0)} / U^k.
k: largest power of U(a + z b) dividing the restriction to a random line; P interpolated on
  {a : a_e <= n-k, |a| = nq - N} (dehomogenized lower set, tensor Newton), checked at random points,
  rational reconstruction from CRT, verified on one further prime.
"""
import random
from fractions import Fraction
from itertools import combinations
from math import isqrt, lcm

import numpy as np
from flint import fmpq_mat, fmpz_mat

from htk.treeflow import tree_flow

PRIME_BITS = 25          # products < 2^50, sums of <= 2^12 products < 2^62 in int64
MAX_SUPPORT = 40000      # lower-set size above which the symbolic route is used
_RNG = random.Random(20261214)


def _is_prime(m):
    if m < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if m % q == 0:
            return m == q
    d, s = m - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):   # deterministic below 3.3e24
        x = pow(a, d, m)
        if x in (1, m - 1):
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def _primes():
    p = (1 << PRIME_BITS) - 1
    while True:
        p -= 2
        if _is_prime(p):
            yield p


def _inv(a, p):
    """Vectorized modular inverse (a != 0 mod p)."""
    a = np.asarray(a, dtype=np.int64) % p
    r = np.ones_like(a)
    e = p - 2
    b = a.copy()
    while e:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


def _slot(n, r, j):
    return n * r + j if j < n else n * n + (j - n) * n + r


class T1Setup:
    """Entry data: integer sources, tree flow, pivot split of A_0, sigma calibration."""

    def __init__(self, G, lamr, H):
        n, N = G.loops, G.ne
        self.G, self.n, self.N, self.H = G, n, N, H
        self.C = [list(map(int, row)) for row in G.cycle_matrix()]
        self.scale = lcm(*(Fraction(x).denominator for row in lamr for x in row)) if H else 1
        src = [[int(self.scale * Fraction(x)) for x in row] for row in lamr]
        src.append([-sum(r[a] for r in src) for a in range(H)])
        self.flow = [[int(x) for x in row] for row in tree_flow(G, src)]
        self.src = src
        Ct = [[self.C[r][e] for r in range(n)] for e in range(N)]
        self.Ct = Ct
        self.b = [Ct[e] + self.flow[e] for e in range(N)]          # (C_e, y_e)
        K0 = n * (n + H)
        self.K0 = K0
        self.D = n * n - 1
        A0 = [[0] * K0 for _ in range(N)]
        for e, b in enumerate(self.b):
            for r in range(n):
                for j in range(n + H):
                    A0[e][_slot(n, r, j)] = b[r] * b[j]
        ech, rank = fmpq_mat(A0).rref()
        if rank != N:
            raise ArithmeticError("A_0 not of full rank")
        piv = [next(j for j in range(K0) if ech[i, j] != 0) for i in range(N)]
        self.P = piv
        self.R = [j for j in range(K0) if j not in set(piv)]
        self.A0 = A0
        self.AP = [[A0[e][j] for j in piv] for e in range(N)]
        self.AR = [[A0[e][j] for j in self.R] for e in range(N)]
        self.detAP = int(fmpz_mat(self.AP).det())
        self.rows = [(r, s) for r in range(n) for s in range(n) if (r, s) != (n - 1, n - 1)]
        self.sigma = None

    # ---------------------------------------------------------------- modular batch
    def prime_data(self, p):
        if self.detAP % p == 0:
            return None
        from flint import nmod_mat
        W = nmod_mat([[x % p for x in row] for row in self.AP], p).inv()
        Wn = np.array([[int(W[i, j]) for j in range(self.N)] for i in range(self.N)], dtype=np.int64)
        ARn = np.array([[x % p for x in row] for row in self.AR], dtype=np.int64)
        WAR = Wn @ ARn % p if self.N < 4096 else None
        bvec = np.array([[x % p for x in b] for b in self.b], dtype=np.int64)       # N x (n+H)
        Ct = np.array([[x % p for x in c] for c in self.Ct], dtype=np.int64)       # N x n
        Cr = np.array(self.C, dtype=np.int64)
        return dict(W=Wn, WAR=WAR, b=bvec, Ct=Ct, CC=np.einsum("re,se->rse", Cr, Cr))

    def batch(self, t, p, pd, xi=None):
        """t: (B, N) int64 mod p.  Returns F(t) = det(G)^{-1} * [Gaussian pairing combination]
        (or, with xi (N,), det[L0 | sum xi_e Y_e]) and U(t), both mod p.  Bad rows flagged."""
        n, N, H, D = self.n, self.N, self.H, self.D
        B = t.shape[0]
        b, Ct = pd["b"], pd["Ct"]
        # X(t) = sum_e t_e b_e C_e^T : (B, n+H, n)
        bC = (b[:, :, None] * Ct[:, None, :]) % p                                 # N x (n+H) x n
        X = np.einsum("be,eks->bks", t, bC) % p
        # Z_0 rows (r,s): slot(r,k) <- X[k][s]
        Z0 = np.zeros((B, D, self.K0), dtype=np.int64)
        for i, (r, s) in enumerate(self.rows):
            for k in range(n + H):
                Z0[:, i, _slot(n, r, k)] = X[:, k, s]
        ZP = Z0[:, :, self.P]
        ZR = Z0[:, :, self.R]
        Zw = np.einsum("bde,ef->bdf", ZP, pd["W"]) % p                               # (B, D, N)
        L0 = (ZR - np.einsum("bdf,fc->bdc", Zw, np.array([[x % p for x in row] for row in self.AR],
                                                           dtype=np.int64)) % p) % p  # (B, D, D-n)
        # Y_e[:, (r,s), j] = t_e delta_{rj} C_e[s] - Zw[:, (r,s), e] C_e[j]
        Y = np.zeros((B, N, D, n), dtype=np.int64)
        for i, (r, s) in enumerate(self.rows):
            Y[:, :, i, r] = (t * Ct[None, :, s]) % p
        Y = (Y - (np.transpose(Zw, (0, 2, 1))[:, :, :, None] * Ct[None, :, None, :]) % p) % p
        # G L0 = [I; 0] by Gauss-Jordan on [L0 | I]
        c = D - n
        Aug = np.concatenate([L0, np.broadcast_to(np.eye(D, dtype=np.int64), (B, D, D))], axis=2).copy()
        detinv = np.ones(B, dtype=np.int64)
        bad = np.zeros(B, dtype=bool)
        ar = np.arange(B)
        for col in range(c):
            nz = Aug[:, col:, col] != 0
            has = nz.any(axis=1)
            bad |= ~has
            pr = np.argmax(nz, axis=1) + col
            swap = pr != col
            if swap.any():
                rows_c = Aug[ar, col].copy()
                Aug[ar, col] = Aug[ar, pr]
                Aug[ar, pr] = rows_c
                detinv = np.where(swap, (p - detinv) % p, detinv)
            pv = Aug[:, col, col] % p
            pv = np.where(pv == 0, 1, pv)
            detinv = detinv * pv % p
            Aug[:, col, :] = Aug[:, col, :] * _inv(pv, p)[:, None] % p
            f = Aug[:, :, col].copy()
            f[:, col] = 0
            Aug = (Aug - f[:, :, None] * Aug[:, col, None, :] % p) % p
        Kn = Aug[:, c:, c:]                                                          # (B, n, D)
        KY = np.einsum("bkd,bedj->bekj", Kn, Y) % p                                   # (B, N, n, n)
        if xi is not None:
            yv = np.einsum("e,bekj->bkj", xi % p, KY) % p
            val = detinv * _det_mod(yv, p) % p
        else:
            inv2t = _inv(2 * t, p)                                                     # (B, N)
            w = {}
            for a, bb in combinations(range(n), 2):
                m = (KY[:, :, :, a, None] * KY[:, :, None, :, bb]
                     - KY[:, :, :, bb, None] * KY[:, :, None, :, a]) % p                # (B, N, n, n)
                m = m * inv2t[:, :, None, None] % p
                w[a, bb] = m.sum(axis=1) % p
            if n == 2:
                comb = w[0, 1][:, 0, 1]
            elif n == 4:
                def wedge(u, v):
                    return (u[:, 0, 1] * v[:, 2, 3] - u[:, 0, 2] * v[:, 1, 3] + u[:, 0, 3] * v[:, 1, 2]
                            + u[:, 2, 3] * v[:, 0, 1] - u[:, 1, 3] * v[:, 0, 2] + u[:, 1, 2] * v[:, 0, 3]) % p
                comb = (wedge(w[0, 1], w[2, 3]) - wedge(w[0, 2], w[1, 3]) + wedge(w[0, 3], w[1, 2])) % p
            else:
                raise NotImplementedError("Gaussian pairing implemented for n = 2, 4")
            val = detinv * comb % p
        M = np.einsum("be,rse->brs", t, pd["CC"]) % p
        U = _det_mod(M, p)
        bad |= (U == 0)
        return val % p, U, bad

    # ---------------------------------------------------------------- calibration
    def calibrate(self, p, pd):
        """sigma = htk linear minor / (det(A_P) det[L0 | sum xi Y]) at one exact point (+-1)."""
        n, N, H = self.n, self.N, self.H
        for _ in range(20):
            t0 = [_RNG.randint(1, 30) for _ in range(N)]
            x0 = [_RNG.randint(-5, 5) for _ in range(self.G.nv - 1)]
            src = [list(r) + [x] for r, x in zip(self.src[:-1], x0)]
            src.append([-sum(r[a] for r in src) for a in range(H + 1)])
            flow = [[int(x) for x in row] for row in tree_flow(self.G, src)]
            xi = [row[H] for row in flow]
            exact = _numeric_linear_minor(self.C, src, flow, n, N, t0)
            if exact == 0:
                continue
            T = np.array([[x % p for x in t0]], dtype=np.int64)
            mine, U, bad = self.batch(T, p, pd, xi=np.array(xi, dtype=np.int64))
            if bad[0] or mine[0] == 0:
                continue
            ex = exact.numerator % p * pow(exact.denominator % p, p - 2, p) % p
            r = ex * pow(int(mine[0]) * (self.detAP % p) % p, p - 2, p) % p
            if r == 1:
                return 1
            if r == p - 1:
                return -1
            raise ArithmeticError("calibration ratio is not +-1 (%d mod %d)" % (r, p))
        raise ArithmeticError("calibration failed")


def _det_mod(M, p):
    """Batched determinant mod p of (B, m, m)."""
    M = M.copy() % p
    B, m, _ = M.shape
    det = np.ones(B, dtype=np.int64)
    ar = np.arange(B)
    for col in range(m):
        nz = M[:, col:, col] != 0
        has = nz.any(axis=1)
        pr = np.argmax(nz, axis=1) + col
        swap = (pr != col) & has
        if swap.any():
            rc = M[ar, col].copy()
            M[ar, col] = M[ar, pr]
            M[ar, pr] = rc
            det = np.where(swap, (p - det) % p, det)
        pv = M[:, col, col]
        det = np.where(has, det * pv % p, 0)
        pv = np.where(pv == 0, 1, pv)
        inv = _inv(pv, p)
        f = M[:, col + 1:, col] * inv[:, None] % p
        M[:, col + 1:, :] = (M[:, col + 1:, :] - f[:, :, None] * M[:, col, None, :] % p) % p
    return det % p


def _numeric_linear_minor(C, sources, flow, n, N, t):
    """htk-normalized linear minor (current_minor.numerator) at numeric integer times, exactly."""
    h = len(sources[0])

    def slot(r, j):
        return n * r + j if j < n else n * n + (j - n) * n + r

    ext = [list(c) + list(y) for c, y in zip(zip(*C), flow)]
    dim = n * (n + h)
    cols = [[0] * dim for _ in range(N)]
    for e, b in enumerate(ext):
        for r in range(n):
            for j, v in enumerate(b):
                cols[e][slot(r, j)] = b[r] * v
    ech, rank = fmpq_mat(cols).rref()
    if rank != N:
        return Fraction(0)
    piv = [next(j for j in range(dim) if ech[i, j] != 0) for i in range(N)]
    comp = [j for j in range(dim) if j not in set(piv)]
    detp = int(fmpz_mat([[row[j] for j in piv] for row in cols]).det())
    sign = (-1) ** (sum(j - i for i, j in enumerate(piv)) + (n * n - 1) * N)
    denom = 1
    matrix = []
    for j in comp:
        w = [Fraction(int(ech[i, j].p), int(ech[i, j].q)) for i in range(N)]
        sc = lcm(*(v.denominator for v in w))
        denom *= sc
        null = [0] * dim
        null[j] = sc
        for pos, v in zip(piv, w):
            null[pos] = -int(v * sc)
        row = []
        for r in range(n):
            con = [sum(null[slot(r, k)] * v for k, v in enumerate(b)) for b in ext]
            for s in range(n):
                if (r, s) != (n - 1, n - 1):
                    row.append(sum(b[s] * c * te for b, c, te in zip(ext, con, t)))
        matrix.append(row)
    d = fmpz_mat(matrix).det() if matrix else 1
    return Fraction(sign * detp * int(d), denom)


# -------------------------------------------------------------------- univariate helpers mod p

def _poly_interp(xs, ys, p):
    """Coefficients (low first) of the interpolating polynomial mod p (Newton)."""
    m = len(xs)
    coef = list(ys)
    for j in range(1, m):
        for i in range(m - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p) % p
    out = [0] * m
    for i in range(m - 1, -1, -1):
        # Horner: out = out*(x - xs[i]) + coef[i]
        new = [0] * m
        for k in range(m - 1):
            new[k + 1] = (new[k + 1] + out[k]) % p
            new[k] = (new[k] - xs[i] * out[k]) % p
        new[0] = (new[0] + coef[i]) % p
        out = new
    return out


def _poly_divmod(a, b, p):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    b = list(b)
    while b and b[-1] == 0:
        b.pop()
    if len(a) < len(b):
        return [0], a
    inv = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        c = a[i + len(b) - 1] * inv % p
        q[i] = c
        if c:
            for j, bj in enumerate(b):
                a[i + j] = (a[i + j] - c * bj) % p
    r = a[:len(b) - 1]
    while r and r[-1] == 0:
        r.pop()
    return q, r


# -------------------------------------------------------------------- lower-set Newton interpolation

class _Lattice:
    """Lower set {a in N^m : a_i <= b, sum_{i in g} a_i <= b (chain groups g), |a| <= d}."""

    def __init__(self, m, b, d, groups=()):
        self.m, self.b, self.d = m, b, d
        gid = [-1] * m
        for k, g in enumerate(groups):
            for i in g:
                gid[i] = k
        ng = len(groups)
        out = [((), (0,) * ng, 0)]
        for i in range(m):
            nxt = []
            g = gid[i]
            for a, gs, tot in out:
                cap = min(b, d - tot) if g < 0 else min(b - gs[g], d - tot)
                for x in range(cap + 1):
                    if g >= 0 and x:
                        gs2 = gs[:g] + (gs[g] + x,) + gs[g + 1:]
                    else:
                        gs2 = gs
                    nxt.append((a + (x,), gs2, tot + x))
            out = nxt
        self.L = np.array([a for a, _, _ in out], dtype=np.int64).reshape(len(out), m)
        self.base = (b + 1) ** np.arange(m, dtype=np.int64)
        self.key = self.L @ self.base
        self.order = np.argsort(self.key)
        self.sorted = self.key[self.order]
        self._shift, self._level = {}, {}

    def __len__(self):
        return len(self.L)

    def shift_index(self, i, delta):
        """Index of nu + delta e_i, -1 where absent."""
        if (i, delta) not in self._shift:
            keys = self.key + delta * self.base[i]
            ok = (self.L[:, i] + delta >= 0) & (self.L[:, i] + delta <= self.b)
            pos = np.searchsorted(self.sorted, keys)
            pos = np.minimum(pos, len(self.sorted) - 1)
            hit = ok & (self.sorted[pos] == keys)
            self._shift[i, delta] = np.where(hit, self.order[pos], -1)
        return self._shift[i, delta]

    def level(self, i, l):
        if (i, l) not in self._level:
            self._level[i, l] = np.nonzero(self.L[:, i] == l)[0]
        return self._level[i, l]


def _newton_monomial(lat, z, vals, p):
    """Values at the points (z_{i, nu_i})_i, nu in the lower set -> monomial coefficients mod p."""
    c = vals.copy() % p
    L, m, b = lat.L, lat.m, lat.b
    for i in range(m):
        zi = [int(v) for v in z[i]]
        down = lat.shift_index(i, -1)
        for j in range(1, b + 1):
            sel = lat.level(i, j) if j == b else np.nonzero(L[:, i] >= j)[0]
            if j < b:
                sel = np.nonzero(L[:, i] >= j)[0]
            invt = np.array([pow((zi[l] - zi[l - j]) % p, p - 2, p) if l >= j else 0 for l in range(b + 1)],
                            dtype=np.int64)
            prev = c.copy()
            c[sel] = (prev[sel] - prev[down[sel]]) % p * invt[L[sel, i]] % p
    for i in range(m):
        zi = [int(v) for v in z[i]]
        T = np.zeros((b + 1, b + 1), dtype=np.int64)
        poly = [1]
        for jj in range(b + 1):
            for l, v in enumerate(poly):
                T[l, jj] = v % p
            new = [0] * (len(poly) + 1)
            for l, v in enumerate(poly):
                new[l + 1] = (new[l + 1] + v) % p
                new[l] = (new[l] - zi[jj] * v) % p
            poly = new
        out = np.zeros_like(c)
        for jj in range(b + 1):
            for l in range(jj + 1):
                tgt = lat.level(i, l)
                srci = lat.shift_index(i, jj - l)[tgt] if jj != l else tgt
                ok = srci >= 0
                out[tgt[ok]] = (out[tgt[ok]] + T[l, jj] * c[srci[ok]]) % p
        c = out
    return c


# -------------------------------------------------------------------- driver

def _ratrec(a, M):
    """Rational reconstruction of a mod M (Wang), |num|, den <= sqrt(M/2); None if none."""
    a %= M
    if a == 0:
        return Fraction(0)
    bound = isqrt(M // 2)
    r0, r1, s0, s1 = M, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    from math import gcd
    if gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1)


CHUNK = 6000


def _batch_chunked(S, pts, p, pd):
    vals, Us, bads = [], [], []
    for i in range(0, len(pts), CHUNK):
        v, U, bad = S.batch(pts[i:i + CHUNK], p, pd)
        vals.append(v)
        Us.append(U)
        bads.append(bad)
    return np.concatenate(vals), np.concatenate(Us), np.concatenate(bads)


def t1_numerator(G, lamr, H, stats=None, max_support=None):
    """{exponent tuple: Fraction} of the maximally U-divided T=1 numerator and its power q,
    or None if the interpolation support exceeds max_support."""
    from htk.series import series_chains
    max_support = MAX_SUPPORT if max_support is None else max_support
    S = T1Setup(G, lamr, H)
    n, N = S.n, S.N
    d0 = n * (n + H) + n // 2 - N            # degree of Numerator^{(0)} = n(n+H+1/2) - N
    primes = _primes()
    p = next(primes)
    pd = S.prime_data(p)
    while pd is None:
        p = next(primes)
        pd = S.prime_data(p)
    sigma = S.calibrate(p, pd)
    # k from a random line
    a = np.array([_RNG.randrange(1, p) for _ in range(N)], dtype=np.int64)
    bvec = np.array([_RNG.randrange(1, p) for _ in range(N)], dtype=np.int64)
    zs = list(range(1, d0 + 3))
    T = np.array([(a + z * bvec) % p for z in zs], dtype=np.int64)
    vals, U, bad = S.batch(T, p, pd)
    if bad.any():
        raise ArithmeticError("degenerate line")
    f = _poly_interp(zs, [int(v) for v in vals], p)
    if f[-1] % p:
        raise ArithmeticError("Gaussian numerator exceeds its degree on a line")
    u = _poly_interp(zs[:n + 1], [int(v) for v in U[:n + 1]], p)
    k = 0
    g = f
    while (k + 1) * n <= d0:
        q_, r_ = _poly_divmod(g, u, p)
        if any(r_):
            break
        g, k = q_, k + 1
    # chain groups; homogenizing edge: an edge of a shortest chain
    chains = series_chains(G)
    hom = min(chains, key=lambda ch: len(ch.edges)).edges[0]
    var = [e for e in range(N) if e != hom]
    vpos = {e: i for i, e in enumerate(var)}
    groups = [[vpos[e] for e in ch.edges if e != hom] for ch in chains]
    groups = [g_ for g_ in groups if len(g_) > 1]
    while k >= 0:
        bdeg, deg = n - k, d0 - n * k
        lat = _Lattice(N - 1, bdeg, deg, groups)
        if len(lat) > max_support:
            if stats is not None:
                stats.update(k=k, support=len(lat))
            return None
        res = _interpolate(S, lat, k, deg, bdeg, primes, p, pd, var, hom)
        if res is not None:
            coeffs = res
            break
        k -= 1
    else:
        raise ArithmeticError("no consistent U-division")
    scal = Fraction((-1) ** (H * n * n) * sigma * S.detAP, S.scale ** (H * n))
    out = {e: c * scal for e, c in coeffs.items() if c}
    if stats is not None:
        stats.update(k=k, support=len(lat), terms=len(out), primes=_LAST_PRIMES[0])
    return out, Fraction(2 * (n + H) + 1 - 2 * k, 2)


_LAST_PRIMES = [0]


def _lattice_values(S, lat, k, bdeg, p, pd, var, hom):
    N, m = S.N, lat.m
    for attempt in range(5):
        z = [np.array(_RNG.sample(range(1, p), bdeg + 1), dtype=np.int64) for _ in range(m)]
        pts = np.ones((len(lat), N), dtype=np.int64)
        for i, e in enumerate(var):
            pts[:, e] = z[i][lat.L[:, i]]
        vals, U, bad = _batch_chunked(S, pts, p, pd)
        if not bad.any():
            break
    else:
        raise ArithmeticError("lattice points hit U = 0 repeatedly")
    Uk = np.ones_like(U)
    for _ in range(k):
        Uk = Uk * U % p
    return _newton_monomial(lat, z, vals * _inv(Uk, p) % p, p)


def _interpolate(S, lat, k, deg, bdeg, primes, p0, pd0, var, hom):
    """CRT over primes of the lattice interpolant of F/U^k; None if inconsistent (k too large)."""
    N = S.N
    tot = lat.L.sum(axis=1)
    last = deg - tot
    invalid = (last < 0) | (last > bdeg)
    valid = np.nonzero(~invalid)[0]
    ex = np.zeros((len(valid), N), dtype=np.int64)
    for i, e in enumerate(var):
        ex[:, e] = lat.L[valid, i]
    ex[:, hom] = last[valid]
    residues, mods = [], []
    rec_prev = None
    p, pd = p0, pd0
    first = True
    while True:
        if not first:
            p = next(primes)
            pd = S.prime_data(p)
            if pd is None:
                continue
        c = _lattice_values(S, lat, k, bdeg, p, pd, var, hom)
        if c[invalid].any():
            return None
        if first:
            # interpolant against the direct value at random points
            tr = np.array([[_RNG.randrange(1, p) for _ in range(N)] for _ in range(3)], dtype=np.int64)
            v2, U2, bad2 = S.batch(tr, p, pd)
            U2k = np.ones_like(U2)
            for _ in range(k):
                U2k = U2k * U2 % p
            want = v2 * _inv(U2k, p) % p
            cv = c[valid]
            for row, w in zip(tr, want):
                pw = np.ones((N, bdeg + 1), dtype=np.int64)
                for j in range(1, bdeg + 1):
                    pw[:, j] = pw[:, j - 1] * row % p
                mon = np.ones(len(valid), dtype=np.int64)
                for e in range(N):
                    mon = mon * pw[e, ex[:, e]] % p
                if int((cv * mon % p).sum() % p) != int(w):
                    return None
        first = False
        residues.append(c[valid])
        mods.append(p)
        nz = np.nonzero(np.any(np.stack(residues) != 0, axis=0))[0]
        M = 1
        for q in mods:
            M *= q
        rec = {}
        okrec = True
        for idx in nz:
            r, Mi = 0, 1
            for res, q in zip(residues, mods):
                x = int(res[idx])
                r = r + Mi * ((x - r) * pow(Mi % q, q - 2, q) % q)
                Mi *= q
            fr = _ratrec(r, M)
            if fr is None:
                okrec = False
                break
            rec[int(idx)] = fr
        if okrec and rec_prev is not None and rec == rec_prev:
            while True:
                q = next(primes)
                pdq = S.prime_data(q)
                if pdq is not None:
                    break
            cq = _lattice_values(S, lat, k, bdeg, q, pdq, var, hom)[valid]
            for idx in range(len(valid)):
                fr = rec.get(idx, Fraction(0))
                if (fr.numerator - fr.denominator * int(cq[idx])) % q:
                    raise ArithmeticError("rational reconstruction failed on the verification prime")
            _LAST_PRIMES[0] = len(mods) + 1
            return {tuple(int(x) for x in ex[idx]): fr for idx, fr in rec.items() if fr}
        rec_prev = rec if okrec else None
        if len(mods) > 60:
            raise ArithmeticError("rational reconstruction did not stabilize")
