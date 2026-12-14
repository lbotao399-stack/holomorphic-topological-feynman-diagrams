"""N=4 SU(2) Yang-Mills, holomorphic twist: exact Q~_0, Q~_1, Q~_2 on polynomials in jet letters.

Letters: x^A_{J,(p,q)} = component of d_{+.+}^p d_{+.-}^q C^A(theta) along theta^J (J subset of {1,2,3}, bit i <-> theta_{i+1},
increasing order), parity 1+|J|.  C^A(theta) = sum_J theta^J x^A_J  (LLC: x_0 = igc, x_I = gamma^I, x_{IJ} = -eps^{IJK} beta_K,
x_123 = b/(ig)).  Colour basis of sl2: 0 = e, 1 = h, 2 = f, [h,e] = 2e, [h,f] = -2f, [e,f] = h; metric g = -2 kappa_std
(g_ef = -2, g_hh = -4) = image of delta_AB of the compact basis with C^A_BC = eps_ABC.

Q_n = (i/2) (-i hbar/(32 pi^2))^n Q~_n  (LLC eq-sum-N4, n >= 0):
  Q~_0 C^A = f^A_BC C^B C^C (odd derivation, anticommutes with theta),
  Q~_n = 1/((n!)^3 (n+1)) int d^3theta  c_{A0 D R1} g^{R1R1'} c_{A1 R1'R2} ... c_{An Rn' E}
          (d_1.d_2)^n  E[prod_j (w^f_j d_1 + w^l_j d_2)^{alpha_j}]  C^D(theta) C^E(theta)  prod_j delta/delta(d^{alpha_j} C^{A_j})(theta),
  E[.] = htk.fan_moments.fan_endpoint_moment (normalized endpoint-weight moments of the n-loop fan, spoke j = htk vertex j),
  delta/delta C^A(theta): even derivation, delta C^B(theta')/delta C^A(theta) = delta^B_A prod_I (theta_I - theta'_I).
Polynomials: dict {sorted tuple of letter ids: Fraction}.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial

import flint

from htk.fan_moments import fan_endpoint_moment
from holography.linalg import Echelon

FULL = 7
CACHE_MAX = 60000
JM = 16                     # jets p, q < JM
W = (1, 0, -1)              # colour weights (units of the adjoint root)


def pc(J):
    return bin(J).count('1')


def tbits(J):
    return [i for i in range(3) if (J >> i) & 1]


def tsgn(K, L):
    """theta^K theta^L = tsgn(K, L) theta^{K|L}; 0 if they overlap."""
    if K & L:
        return 0
    inv = sum(1 for k in tbits(K) for l in tbits(L) if k > l)
    return -1 if inv & 1 else 1


# ---------------------------------------------------------------- letters
def lid(J, p, q, col):
    return ((J * JM + p) * JM + q) * 3 + col


NL = 8 * JM * JM * 3
LJ = [0] * NL
LP = [0] * NL
LQ = [0] * NL
LC = [0] * NL
LPAR = [0] * NL
for _J in range(8):
    for _p in range(JM):
        for _q in range(JM):
            for _c in range(3):
                _i = lid(_J, _p, _q, _c)
                LJ[_i], LP[_i], LQ[_i], LC[_i] = _J, _p, _q, _c
                LPAR[_i] = (1 + pc(_J)) & 1


def is_c0(x):
    return LJ[x] == 0 and LP[x] == 0 and LQ[x] == 0


def ksort(seq):
    """Koszul sort: (sign, tuple); sign 0 if an odd letter repeats."""
    seq = list(seq)
    s = 1
    for i in range(1, len(seq)):
        x = seq[i]
        px = LPAR[x]
        j = i - 1
        while j >= 0 and seq[j] > x:
            if px and LPAR[seq[j]]:
                s = -s
            seq[j + 1] = seq[j]
            j -= 1
        seq[j + 1] = x
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1] and LPAR[seq[i]]:
            return 0, None
    return s, tuple(seq)


def padd(acc, key, c):
    v = acc.get(key, 0) + c
    if v:
        acc[key] = v
    else:
        acc.pop(key, None)


def pmul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            s, key = ksort(ma + mb)
            if s:
                padd(out, key, s * ca * cb)
    return out


def plin(terms):
    out = {}
    for c, v in terms:
        if c:
            for k, x in v.items():
                padd(out, k, c * x)
    return out


# ---------------------------------------------------------------- sl2 data
FST = [[[0] * 3 for _ in range(3)] for _ in range(3)]   # FST[A][B][C] = f^A_BC
FST[0][1][0], FST[0][0][1] = 2, -2
FST[2][1][2], FST[2][2][1] = -2, 2
FST[1][0][2], FST[1][2][0] = 1, -1
G = [[0, 0, -2], [0, -4, 0], [-2, 0, 0]]
GI = [[0, 0, F(-1, 2)], [0, F(-1, 4), 0], [F(-1, 2), 0, 0]]
CL = [[[sum(G[A][D] * FST[D][B][C] for D in range(3)) for C in range(3)] for B in range(3)] for A in range(3)]


def _colour_table(n):
    """tab[(B_0..B_n)] = [(D, E, sum_A prod_j g^{B_j A_j} c_{A_0 D R_1} g^{R_1R_1'} ... c_{A_n R_n' E})]:
    spoke j is a propagator g^{-1} from the letter of colour B_j to the vertex leg A_j."""
    low = _colour_table_low(n)
    tab = {}
    for Bs in product(range(3), repeat=n + 1):
        acc = {}
        for As in product(range(3), repeat=n + 1):
            w = F(1)
            for b, a in zip(Bs, As):
                w *= GI[b][a]
                if not w:
                    break
            if not w:
                continue
            for (D, E, v) in low.get(As, []):
                acc[(D, E)] = acc.get((D, E), 0) + w * v
        lst = [(D, E, v) for (D, E), v in sorted(acc.items()) if v]
        if lst:
            tab[Bs] = lst
    return tab


def _colour_table_low(n):
    tab = {}
    for As in product(range(3), repeat=n + 1):
        for D in range(3):
            # vector over R_1 (lowered last index) after vertex 0
            vec = {R: F(CL[As[0]][D][R]) for R in range(3) if CL[As[0]][D][R]}
            for j in range(1, n + 1):
                nv = {}
                for R, a in vec.items():
                    for Rp in range(3):
                        gi = GI[R][Rp]
                        if not gi:
                            continue
                        for R2 in range(3):
                            v = CL[As[j]][Rp][R2]
                            if v:
                                nv[R2] = nv.get(R2, 0) + a * gi * v
                vec = {k: v for k, v in nv.items() if v}
            for E, v in vec.items():
                tab.setdefault(As, []).append((D, E, v))
    return tab


COLOUR = {n: _colour_table(n) for n in (1, 2, 3, 4)}


# ---------------------------------------------------------------- functional derivative signs
def _gmul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if set(ma) & set(mb):
                continue
            seq = list(ma) + list(mb)
            inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            key = tuple(sorted(seq))
            out[key] = out.get(key, 0) + (-1) ** inv * ca * cb
    return {k: v for k, v in out.items() if v}


def _sigma(J):
    """delta x_J / delta C(theta) = SIGMA[J] theta^{J^c} (generators theta_i -> i, theta'_i -> 3 + i)."""
    delta = {(): 1}
    for i in range(3):
        delta = _gmul(delta, {(i,): 1, (3 + i,): -1})
    Jc = FULL ^ J
    eps = {tuple(3 + i for i in tbits(Jc)): tsgn(Jc, J)}
    prod_ = _gmul(eps, delta)
    res = {}
    for m, c in prod_.items():
        if set((3, 4, 5)) <= set(m):
            A = tuple(i for i in m if i < 3)
            res[A] = res.get(A, 0) + c * (-1) ** (3 * len(A))
    assert len(res) == 1 and list(res) == [tuple(tbits(Jc))], (J, res)
    return list(res.values())[0]


SIGMA = [_sigma(J) for J in range(8)]


# ---------------------------------------------------------------- Q~_0
@lru_cache(maxsize=None)
def q0_letter(x, rel):
    """Q~_0 on one letter: dict {sorted 2-tuple: coeff}; rel: drop undifferentiated c."""
    J, p, q, A = LJ[x], LP[x], LQ[x], LC[x]
    out = {}
    s0 = -1 if pc(J) & 1 else 1
    for K in range(8):
        if K & ~J:
            continue
        L = J ^ K
        sKL = tsgn(K, L) * (-1 if ((1 + pc(K)) * pc(L)) & 1 else 1)
        for p1 in range(p + 1):
            for q1 in range(q + 1):
                cb = comb(p, p1) * comb(q, q1)
                for B in range(3):
                    for C in range(3):
                        f = FST[A][B][C]
                        if not f:
                            continue
                        y1 = lid(K, p1, q1, B)
                        y2 = lid(L, p - p1, q - q1, C)
                        if rel and (is_c0(y1) or is_c0(y2)):
                            continue
                        s, key = ksort((y1, y2))
                        if s:
                            padd(out, key, s0 * sKL * cb * f * s)
    return out


_Q0M = {}


def q0_mono(m, rel=True):
    key0 = (m, rel)
    r = _Q0M.get(key0)
    if r is not None:
        return r
    out = {}
    sp = 1
    for i, x in enumerate(m):
        for pair, c in q0_letter(x, rel).items():
            s, key = ksort(m[:i] + pair + m[i + 1:])
            if s:
                padd(out, key, sp * s * c)
        if LPAR[x]:
            sp = -sp
    if len(_Q0M) > CACHE_MAX:
        _Q0M.clear()
    _Q0M[key0] = out
    return out


# ---------------------------------------------------------------- Q~_n, n >= 1
@lru_cache(maxsize=None)
def jet_table(n, jets):
    """jets: tuple over spokes j = 0..n of (p_j, q_j).  Returns tuple of (coeff, jet of output D, jet of output E)."""
    res = {}
    norm = F(1, factorial(n) ** 3 * (n + 1))
    P = sum(p for p, _ in jets)
    Q = sum(q for _, q in jets)
    choices = [[(ap, am) for ap in range(p + 1) for am in range(q + 1)] for (p, q) in jets]
    for k in range(n + 1):
        ck = comb(n, k) * (-1) ** (n - k)
        for splits in product(*choices):
            w = 1
            pairs = []
            Ap = Am = 0
            for (p, q), (ap, am) in zip(jets, splits):
                w *= comb(p, ap) * comb(q, am)
                pairs.append((ap + am, p + q - ap - am))
                Ap += ap
                Am += am
            mom = fan_endpoint_moment(tuple(pairs))
            key = ((k + Ap, n - k + Am), (n - k + P - Ap, k + Q - Am))
            res[key] = res.get(key, 0) + norm * ck * w * mom
    return tuple((c, j1, j2) for (j1, j2), c in res.items() if c)


_QNM = {}


def qn_mono(m, n):
    key0 = (m, n)
    r = _QNM.get(key0)
    if r is not None:
        return r
    Y = len(m)
    out = {}
    par = [LPAR[x] for x in m]
    ctab_n = COLOUR[n]
    for S in combinations(range(Y), n + 1):
        Ks = [FULL ^ LJ[m[s]] for s in S]
        Ktot = 0
        ok = True
        for K in Ks:
            if Ktot & K:
                ok = False
                break
            Ktot |= K
        if not ok:
            continue
        Sset = set(S)
        sign = 1
        acc = 0
        for idx, s in enumerate(S):
            nodd = 0
            for t in range(s):
                if t not in Sset:
                    nodd += par[t]
            if (pc(Ks[idx]) * nodd) & 1:
                sign = -sign
            sign *= SIGMA[LJ[m[s]]]
            sign *= tsgn(acc, Ks[idx])
            acc |= Ks[idx]
        rest = tuple(m[t] for t in range(Y) if t not in Sset)
        Kc = FULL ^ Ktot
        nK = pc(Ktot)
        sKc = tsgn(Kc, Ktot)
        Ls = [L for L in range(8) if not (L & ~Kc)]
        letters = [m[s] for s in S]
        for perm in permutations(range(n + 1)):
            cols = tuple(LC[letters[perm[j]]] for j in range(n + 1))
            ctab = ctab_n.get(cols)
            if not ctab:
                continue
            jets = tuple((LP[letters[perm[j]]], LQ[letters[perm[j]]]) for j in range(n + 1))
            jtab = jet_table(n, jets)
            for L in Ls:
                M = Kc ^ L
                sLM = tsgn(L, M)
                if ((1 + pc(L)) * pc(M)) & 1:
                    sLM = -sLM
                if (nK * (pc(L) + pc(M))) & 1:     # (1+|L|)+(1+|M|) = |L|+|M| mod 2
                    sLM = -sLM
                sLM *= sKc * sign
                for (D, E, cv) in ctab:
                    for (jc, j1, j2) in jtab:
                        if j1[0] >= JM or j1[1] >= JM or j2[0] >= JM or j2[1] >= JM:
                            raise ValueError("jet bound")
                        y1 = lid(L, j1[0], j1[1], D)
                        y2 = lid(M, j2[0], j2[1], E)
                        s2, key = ksort((y1, y2) + rest)
                        if s2:
                            padd(out, key, sLM * cv * jc * s2)
    if len(_QNM) > CACHE_MAX:
        _QNM.clear()
    _QNM[key0] = out
    return out


def apply(op, v):
    """op: function monomial -> poly; v: poly."""
    out = {}
    for m, c in v.items():
        for k, x in op(m).items():
            padd(out, k, c * x)
    return out


def Q0(v, rel=True):
    return apply(lambda m: q0_mono(m, rel), v)


def Qn(v, n):
    if n == 0:
        return Q0(v)
    return apply(lambda m: qn_mono(m, n), v)


# ---------------------------------------------------------------- symmetries (even derivations, substitution action)
_DER_CACHES = []


def clear_caches():
    for c in _DER_CACHES:
        c.clear()
    _Q0M.clear()
    _QNM.clear()


def _even_derivation(letter_map):
    cache = {}
    _DER_CACHES.append(cache)

    def op(m):
        r = cache.get(m)
        if r is not None:
            return r
        if len(cache) > CACHE_MAX:
            cache.clear()
        out = {}
        for i, x in enumerate(m):
            for y, c in letter_map(x):
                s, key = ksort(m[:i] + (y,) + m[i + 1:])
                if s:
                    padd(out, key, s * c)
        cache[m] = out
        return out
    return op


def _lm_gauge_e(x):
    A = LC[x]
    base = x - A
    return [(base + C, FST[A][0][C]) for C in range(3) if FST[A][0][C]]


def _theta_raise(a, b):
    """X = theta_a d/dtheta_b (left derivative): returns map J -> (K, sign) with X theta^J = sign theta^K."""
    res = {}
    for J in range(8):
        if not (J >> b) & 1:
            continue
        s = (-1) ** sum(1 for i in tbits(J) if i < b)
        J1 = J ^ (1 << b)
        if (J1 >> a) & 1:
            continue
        s *= (-1) ** sum(1 for i in tbits(J1) if i < a)
        res[J] = (J1 | (1 << a), s)
    return res


def _lm_theta(a, b):
    tab = _theta_raise(a, b)
    inv = {K: (J, s) for J, (K, s) in tab.items()}   # substitution: D x_K = s x_J

    def lm(x):
        K = LJ[x]
        if K not in inv:
            return []
        J, s = inv[K]
        return [(lid(J, LP[x], LQ[x], LC[x]), s)]
    return lm


def _lm_R(x):
    q = LQ[x]
    if q == 0:
        return []
    return [(lid(LJ[x], LP[x] + 1, q - 1, LC[x]), q)]


def _lm_gauge(B):
    def lm(x):
        A = LC[x]
        base = x - A
        return [(base + C, FST[A][B][C]) for C in range(3) if FST[A][B][C]]
    return lm


def _lm_RL(x):
    p = LP[x]
    if p == 0:
        return []
    return [(lid(LJ[x], p - 1, LQ[x] + 1, LC[x]), p)]


D_E = _even_derivation(_lm_gauge_e)
D_12 = _even_derivation(_lm_theta(0, 1))
D_23 = _even_derivation(_lm_theta(1, 2))
D_R = _even_derivation(_lm_R)
# lowering operators (equivariance checks only)
D_F = _even_derivation(_lm_gauge(2))
D_21 = _even_derivation(_lm_theta(1, 0))
D_32 = _even_derivation(_lm_theta(2, 1))
D_RL = _even_derivation(_lm_RL)


def _lm_tot(a):
    """total derivative d_{+a} (a = 0: +., a = 1: -.) on letters."""
    def lm(x):
        p, q = LP[x], LQ[x]
        if a == 0:
            return [(lid(LJ[x], p + 1, q, LC[x]), 1)]
        return [(lid(LJ[x], p, q + 1, LC[x]), 1)]
    return lm


D_TOT = (_even_derivation(_lm_tot(0)), _even_derivation(_lm_tot(1)))


# ---------------------------------------------------------------- exact dense linear algebra (python-flint, over Q)
def _fq(x):
    return F(int(x.p), int(x.q))


def _rref_piv(M, integral):
    """rref of a flint matrix; returns (entry getter (r, j) -> Fraction, pivot columns)."""
    if integral:
        R, den, rank = M.rref()
        den = int(den)
        get = lambda r, j: F(int(R[r, j]), den)
    else:
        R, rank = M.rref()
        get = lambda r, j: _fq(R[r, j])
    piv = []
    c = 0
    for r in range(rank):
        while R[r, c] == 0:
            c += 1
        piv.append(c)
        c += 1
    return get, piv


def _is_int(x):
    return getattr(x, 'denominator', 1) == 1


def _dense(rows_of, nrows, ncols, integral):
    M = (flint.fmpz_mat if integral else flint.fmpq_mat)(nrows, ncols)
    for (r, j, x) in rows_of:
        M[r, j] = int(x) if integral else flint.fmpq(x.numerator, x.denominator)
    return M


def _null_dense(M, integral):
    """basis of the right kernel of M as an fmpq_mat (n x k) in canonical rref-free-column form."""
    n = M.ncols()
    get, piv = _rref_piv(M, integral)
    ps = set(piv)
    free = [f for f in range(n) if f not in ps]
    K = flint.fmpq_mat(n, len(free))
    for c, f in enumerate(free):
        K[f, c] = 1
        for r, p in enumerate(piv):
            a = get(r, f)
            if a:
                K[p, c] = flint.fmpq(-a.numerator, a.denominator)
    return K


def _kernel(images, n=None, chunk=2500):
    """images[i] = image (dict) of basis vector i; kernel basis as dicts {i: Fraction} (rows of an rref)."""
    n = len(images) if n is None else n
    keys = sorted({k for v in images for k in v})
    if not keys:
        return [{i: F(1)} for i in range(n)]
    kidx = {k: r for r, k in enumerate(keys)}
    nch = (len(keys) + chunk - 1) // chunk
    buckets = [[] for _ in range(nch)]
    integral = True
    for j, v in enumerate(images):
        for k, x in v.items():
            r = kidx[k]
            buckets[r // chunk].append((r % chunk, j, x))
            if integral and not _is_int(x):
                integral = False
    K = None
    for ci in range(nch):
        nr = min(chunk, len(keys) - ci * chunk)
        A = _dense(buckets[ci], nr, n, integral)
        buckets[ci] = None
        if K is None:
            K = _null_dense(A, integral)
        else:
            if K.ncols() == 0:
                break
            AK = flint.fmpq_mat(A) * K if integral else A * K
            K = K * _null_dense(AK, False)
    if K.ncols() == 0:
        return []
    KT = K.transpose()
    get, piv = _rref_piv(KT, False)
    return [{j: get(r, j) for j in range(n) if KT.nrows() and get(r, j)} for r in range(len(piv))]


# ---------------------------------------------------------------- sectors
def types_of(npl, nmi):
    T = []
    for J in range(8):
        for p in range(npl + 1):
            for q in range(nmi + 1):
                if J == 0 and p + q == 0:
                    continue
                T.append((J, p, q))
    T.sort(key=lambda t: lid(t[0], t[1], t[2], 0))
    return T


def theta_vec(J):
    return tuple((J >> i) & 1 for i in range(3))


def enumerate_taus(theta, npl, nmi, Y):
    """type multisets: tuples of ((J,p,q), mult) in letter order."""
    T = types_of(npl, nmi)
    out = []

    def rec(i, Yl, t, pp, qq, acc):
        if Yl == 0:
            if t == theta and pp == npl and qq == nmi:
                out.append(tuple(acc))
            return
        if i >= len(T):
            return
        J, p, q = T[i]
        tj = theta_vec(J)
        maxk = 3 if (1 + pc(J)) & 1 else Yl
        for k in range(min(maxk, Yl), -1, -1):
            nt = tuple(t[a] + k * tj[a] for a in range(3))
            if any(nt[a] > theta[a] for a in range(3)) or pp + k * p > npl or qq + k * q > nmi:
                continue
            if k:
                acc.append((T[i], k))
            rec(i + 1, Yl - k, nt, pp + k * p, qq + k * q, acc)
            if k:
                acc.pop()

    rec(0, Y, (0, 0, 0), 0, 0, [])
    return out


def kind_of(tau):
    ks = []
    for (J, p, q), k in tau:
        ks += [(pc(J), p + q)] * k
    return tuple(sorted(ks))


def gauge_inv(tau):
    """basis of gauge invariants in the colour space of tau (weight 0, killed by D_E)."""
    per = []
    for (J, p, q), k in tau:
        base = lid(J, p, q, 0)
        ferm = (1 + pc(J)) & 1
        it = combinations(range(3), k) if ferm else combinations_with_replacement(range(3), k)
        per.append([(tuple(base + c for c in cs), sum(W[c] for c in cs)) for cs in it])
    monos = []

    def rec(i, acc, w):
        if i == len(per):
            if w == 0:
                monos.append(acc)
            return
        for t, wt in per[i]:
            rec(i + 1, acc + t, w + wt)
    rec(0, (), 0)
    if not monos:
        return []
    imgs = [D_E(m) for m in monos]
    ker = _kernel(imgs)
    return [{monos[i]: c for i, c in k.items()} for k in ker]


def rref(vecs, chunk=4000):
    """basis of span(vecs) (independent, as given up to a rational change of basis) with pivot keys:
    list of (pivot key, vec); the square matrix (vec_i[pivot_j]) is the identity."""
    vecs = [v for v in vecs if v]
    if not vecs:
        return []
    keys = sorted({k for v in vecs for k in v})
    k = len(vecs)
    chosen = []
    rank = 0
    for start in range(0, len(keys), chunk):
        cols = chosen + keys[start:start + chunk]
        cidx = {c: j for j, c in enumerate(cols)}
        ent = [(i, cidx[c], x) for i, v in enumerate(vecs) for c, x in v.items() if c in cidx]
        integral = all(_is_int(x) for _, _, x in ent)
        M = _dense(ent, k, len(cols), integral)
        get, piv = _rref_piv(M, integral)
        chosen = [cols[p] for p in piv]
        rank = len(piv)
        if rank == k:
            break
    # independent combinations: rows of the rref restricted to chosen pivots; reconstruct full vectors
    sub = flint.fmpq_mat(k, len(chosen))
    for i, v in enumerate(vecs):
        for j, c in enumerate(chosen):
            x = v.get(c)
            if x:
                sub[i, j] = flint.fmpq(x.numerator, x.denominator)
    # find combinations T (rank x k) with T sub = I: take rank independent rows of sub
    get, rpiv = _rref_piv(sub.transpose(), False)      # pivot columns of sub^T = independent rows of sub
    S = flint.fmpq_mat(rank, rank)
    for a, i in enumerate(rpiv):
        for j in range(rank):
            S[a, j] = sub[i, j]
    T = S.inv()
    out = []
    for b in range(rank):
        w = plin([(_fq(T[b, a]), vecs[rpiv[a]]) for a in range(rank) if T[b, a] != 0])
        out.append((chosen[b], w))
    return out


class GBasis:
    """G = SU(2)_gauge x SU(3) x SU(2)_R invariant basis of the sector (theta;npl,nmi)_Y, organized by kind blocks."""

    def __init__(self, theta, npl, nmi, Y, log=None):
        self.sector = (theta, npl, nmi, Y)
        taus = enumerate_taus(theta, npl, nmi, Y)
        by = {}
        for t in taus:
            by.setdefault(kind_of(t), []).append(t)
        self.blocks = {}
        self.ngauge = 0
        self.vecs = []
        self.pivots = []
        for kappa in sorted(by):
            vecs = []
            for t in by[kappa]:
                vecs += gauge_inv(t)
            self.ngauge += len(vecs)
            if not vecs:
                continue
            imgs = []
            for v in vecs:
                img = {}
                for oi, op in enumerate((D_12, D_23, D_R)):
                    for k, x in apply(op, v).items():
                        img[(oi,) + k] = x
                imgs.append(img)
            ker = _kernel(imgs)
            if log:
                log("  kappa block %s: gauge inv %d, image keys %d, G-inv %d" % (kappa, len(vecs), len({k for v in imgs for k in v}), len(ker)))
            if not ker:
                continue
            gv = [plin([(c, vecs[i]) for i, c in k.items()]) for k in ker]
            rr = rref(gv)
            self.blocks[kappa] = (len(self.vecs), len(rr))
            for c, v in rr:
                self.pivots.append(c)
                self.vecs.append(v)
        self.index = {c: i for i, c in enumerate(self.pivots)}
        self.dim = len(self.vecs)

    def coords(self, w, verify=True):
        """coordinates of a G-invariant polynomial w; verify: exact reconstruction."""
        co = {}
        for c, i in self.index.items():
            a = w.get(c)
            if a:
                co[i] = a
        if verify:
            r = dict(w)
            for i, a in co.items():
                for k, x in self.vecs[i].items():
                    padd(r, k, -a * x)
            if r:
                raise ArithmeticError("not in the G-invariant span: %d residual terms" % len(r))
        return co

    def vec(self, co):
        return plin([(a, self.vecs[i]) for i, a in co.items()])


def matrix(op, src, tgt, verify=True):
    """columns: coords in tgt of op(src basis vector j)."""
    return [tgt.coords(op(v), verify) for v in src.vecs]


# ------------------------------------------------------------------ O_0
BETA = {1: (-1, 6), 2: (1, 5), 3: (-1, 3)}        # beta_1 = -x_23, beta_2 = x_13, beta_3 = -x_12
GAM = {1: 1, 2: 2, 3: 4}                           # gamma^I = x_I


def build_O0():
    """O_0 = -eps^{IJK} (gamma^L . beta_I)(gamma^M . beta_J)(beta_L . beta_M x beta_K)  [2304.10155 / LLC supplement],
    a.b = g_AB a^A b^B, a.(b x c) = c_ABC a^A b^B c^C (images of delta_ab, eps_abc)."""
    eps = {(1, 2, 3): 1, (2, 3, 1): 1, (3, 1, 2): 1, (1, 3, 2): -1, (3, 2, 1): -1, (2, 1, 3): -1}
    out = {}
    pairs = [(a, b, G[a][b]) for a in range(3) for b in range(3) if G[a][b]]
    trip = [(a, b, c, CL[a][b][c]) for a in range(3) for b in range(3) for c in range(3) if CL[a][b][c]]
    for (I, J, K), e in eps.items():
        for L in (1, 2, 3):
            for M in (1, 2, 3):
                sI, jI = BETA[I]
                sJ, jJ = BETA[J]
                sL, jL = BETA[L]
                sM, jM = BETA[M]
                sK, jK = BETA[K]
                for a1, b1, g1 in pairs:
                    for a2, b2, g2 in pairs:
                        for c1, c2, c3, t in trip:
                            seq = (lid(GAM[L], 0, 0, a1), lid(jI, 0, 0, b1), lid(GAM[M], 0, 0, a2), lid(jJ, 0, 0, b2),
                                   lid(jL, 0, 0, c1), lid(jM, 0, 0, c2), lid(jK, 0, 0, c3))
                            s, key = ksort(seq)
                            if s:
                                padd(out, key, -e * g1 * g2 * t * sI * sJ * sL * sM * sK * s)
    c0 = min(out.values(), key=abs)
    return {k: F(v) / c0 for k, v in out.items()}


# ---------------------------------------------------------------- exact linear algebra on coordinate dicts
def rank_cols(cols, nrows):
    if not any(cols):
        return 0
    ent = [(i, j, x) for j, v in enumerate(cols) for i, x in v.items()]
    integral = all(_is_int(x) for _, _, x in ent)
    M = _dense(ent, nrows, len(cols), integral)
    return M.rank()


def kernel_cols(cols, nrows=None):
    return _kernel(cols, n=len(cols))


def solve(cols, rhs, nrows):
    """x (dict over column indices) with sum_j x_j cols[j] = rhs, or None."""
    m = len(cols)
    ent = [(i, j, x) for j, v in enumerate(cols) for i, x in v.items()] + [(i, m, x) for i, x in rhs.items()]
    M = _dense(ent, nrows, m + 1, False)
    get, piv = _rref_piv(M, False)
    if piv and piv[-1] == m:
        return None
    x = {}
    for r, p in enumerate(piv):
        a = get(r, m)
        if a:
            x[p] = a
    return x


def apply_cols(cols, x):
    out = {}
    for j, a in x.items():
        for i, b in cols[j].items():
            padd(out, i, a * b)
    return out
