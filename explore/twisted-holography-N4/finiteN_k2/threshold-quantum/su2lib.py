"""SU(2) relative cochains of the holomorphic twist in a fixed charge box, as exact component polynomials.

Letters: repository superfield coefficients X_{a,b,S} (code/holography/bg_words.n4_letters).
Colour components of a traceless 2x2 letter: H=(0,0) entry, E=(0,1), F=(1,0)  (X = x_H H + x_E E + x_F F).
Monomial key = oddmask | (packed even exponents << NODD), as in finiteN_k2/threshold/boundary.py.

Invariant spanning set (FFT for SO(3)): per letter multiset, products of length-2 traces and at most one
length-3 trace.  Q_0 = repository letter differential (constant ghost dropped), a derivation on traces.
Q_1 = two-spoke fan, gamma^I--beta_I channel (the only channel on derivative-free gamma,beta inputs):
    Q_1 F = sum_I sum_{a,b} P_ab(c1,c2) d/dgamma^I_a d/dbeta_I,b F,
    P_ab = sum_R tr([t_R,c1] e^a) tr([t_R',c2] e^b) - (c1<->c2),  sum_R t_R(x)t_R' = H(x)H/2 + E(x)F + F(x)E,
    c1 = X_{1,0,{}}, c2 = X_{0,1,{}}, (e^H,e^E,e^F) = (H/2,F,E) dual basis.  Overall normalization dropped.
"""
import sys
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
from holography import bg_words, rank_mod, uN_q0  # noqa: E402

ALG, KEYS = bg_words.n4_letters(24)
KEYIDX = {k: i for i, k in enumerate(KEYS)}
EVAL = uN_q0.Evaluator(ALG, 2, special=True)
ENTRY = {(0, 0): 0, (0, 1): 1, (1, 0): 2}  # H, E, F
P1, P2 = rank_mod.P1, rank_mod.P2


def L(a, b, S):
    return KEYIDX[(a, b, tuple(S))]


GAMMA = (L(0, 0, (1,)), L(0, 0, (2,)), L(0, 0, (3,)))
BETA = (L(0, 0, (2, 3)), L(0, 0, (1, 3)), L(0, 0, (1, 2)))
BETA_SIGN = (1, -1, 1)
C1, C2 = L(1, 0, ()), L(0, 1, ())


def fits(w, box):
    return all(x <= y for x, y in zip(w, box))


class Box:
    """Component packing for all letters of weight <= box."""

    def __init__(self, box, extra=()):
        self.box = tuple(box)
        self.letters = sorted({i for i in range(ALG.n) if fits(ALG.w[i], box)} | set(extra))
        self.odd, self.even = {}, {}
        for x in self.letters:
            t = self.odd if ALG.par[x] else self.even
            for a in range(3):
                t[x, a] = len(t) + (3 if t is self.odd else 0)  # odd bits 0,1,2 = theta_1,2,3
        self.NODD = len(self.odd) + 3
        self.MASK = (1 << self.NODD) - 1
        self.BITS = 5

    def pack(self, syms):
        key = 0
        for (x, i, j) in syms:
            c = (x, ENTRY[i, j])
            if c in self.odd:
                key += 1 << self.odd[c]
            else:
                key += 1 << (self.NODD + self.BITS * self.even[c])
        return key

    # --- polynomial algebra
    @staticmethod
    def add(target, poly, factor=1):
        for k, c in poly.items():
            v = target.get(k, 0) + factor * c
            if v:
                target[k] = v
            else:
                target.pop(k, None)

    def mul(self, A, B):
        M = self.MASK
        out = defaultdict(int)
        for i, a in A.items():
            io = i & M
            for j, b in B.items():
                s = crossing(io, j & M)
                if s:
                    out[i + j] += s * a * b
        return {k: v for k, v in out.items() if v}

    def trace(self, word):
        return self._trace(word)

    @cache
    def _trace(self, word):
        return {self.pack(s): c for s, c in EVAL.trace(word).items()}

    def product(self, words):
        v = {0: 1}
        for w in words:
            v = self.mul(v, self.trace(w))
            if not v:
                break
        return v

    def Q0(self, words):
        """Q_0 on an ordered product of trace words (graded derivation)."""
        out = {}
        n = len(words)
        suffix = [None] * (n + 1)
        suffix[n] = {0: 1}
        for k in range(n - 1, -1, -1):
            suffix[k] = self.mul(self.trace(words[k]), suffix[k + 1])
        left = {0: 1}
        par = 0
        for k, w in enumerate(words):
            dw = self._dtrace(w)
            if dw and left:
                self.add(out, self.mul(self.mul(left, dw), suffix[k + 1]), -1 if par else 1)
            left = self.mul(left, self.trace(w))
            par ^= ALG.pword(w)
        return out

    @cache
    def _dtrace(self, w):
        dw = {}
        for nw, c in ALG.Qword(w).items():
            self.add(dw, self.trace(nw), c)
        return dw

    # --- derivatives on component variables
    def comp_bit(self, x, a):
        if (x, a) in self.odd:
            return ("o", self.odd[x, a])
        return ("e", self.even[x, a])

    def deriv(self, poly, x, a):
        kind, k = self.comp_bit(x, a)
        out = {}
        M = self.MASK
        if kind == "o":
            bit = 1 << k
            for key, c in poly.items():
                if key & bit:
                    s = -1 if ((key & M) & (bit - 1)).bit_count() & 1 else 1
                    out[key ^ bit] = out.get(key ^ bit, 0) + s * c
        else:
            sh = self.NODD + self.BITS * k
            unit = 1 << sh
            for key, c in poly.items():
                e = (key >> sh) & ((1 << self.BITS) - 1)
                if e:
                    out[key - unit] = out.get(key - unit, 0) + e * c
        return {k2: v for k2, v in out.items() if v}

    def monomial(self, comps):
        """Ordered product of components [(x,a),...] -> poly."""
        v = {0: 1}
        for (x, a) in comps:
            kind, k = self.comp_bit(x, a)
            key = (1 << k) if kind == "o" else (1 << (self.NODD + self.BITS * k))
            v = self.mul(v, {key: 1})
        return v


@lru_cache(maxsize=1 << 18)
def crossing(left, right):
    if left & right:
        return 0
    parity = 0
    while left:
        bit = left & -left
        parity ^= ((bit - 1) & right).bit_count() & 1
        left ^= bit
    return -1 if parity else 1


# ---------------- sl2 data in basis (H,E,F)
BASIS = [((1, 0), (0, -1)), ((0, 1), (0, 0)), ((0, 0), (1, 0))]
DUAL = [((Fraction(1, 2), 0), (0, Fraction(-1, 2))), ((0, 0), (1, 0)), ((0, 1), (0, 0))]
CASIMIR = [(Fraction(1, 2), 0, 0), (1, 1, 2), (1, 2, 1)]  # coeff, R, R'


def mm(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)) for i in range(2))


def msub(A, B):
    return tuple(tuple(A[i][j] - B[i][j] for j in range(2)) for i in range(2))


def tr(A):
    return A[0][0] + A[1][1]


@cache
def K_tensor():
    """K[a][b][A][B] = sum_R w tr([t_R,e_A] e^a) tr([t_R',e_B] e^b)."""
    K = {}
    for a in range(3):
        for b in range(3):
            for A in range(3):
                for B in range(3):
                    s = 0
                    for w, R, R2 in CASIMIR:
                        x = tr(mm(msub(mm(BASIS[R], BASIS[A]), mm(BASIS[A], BASIS[R])), DUAL[a]))
                        y = tr(mm(msub(mm(BASIS[R2], BASIS[B]), mm(BASIS[B], BASIS[R2])), DUAL[b]))
                        s += w * x * y
                    if s:
                        K[a, b, A, B] = Fraction(s)
    return K


def P_poly(box, a, b, c1=None, c2=None):
    """P_ab = sum_{A,B} (K_abAB + K_abBA) c1_A c2_B as a poly (rational coefficients)."""
    c1 = C1 if c1 is None else c1
    c2 = C2 if c2 is None else c2
    K = K_tensor()
    out = {}
    for A in range(3):
        for B in range(3):
            k = K.get((a, b, A, B), 0) + K.get((a, b, B, A), 0)
            if k:
                box.add(out, box.monomial([(c1, A), (c2, B)]), k)
    return out


def Q1_gamma_beta(box, poly, signs=(1, 1, 1)):
    """Q_1 on a polynomial in gamma, beta components (gamma^I--beta_I fan channel)."""
    out = {}
    for I in range(3):
        g, bt = GAMMA[I], BETA[I]
        s = signs[I] * BETA_SIGN[I]  # beta_I = BETA_SIGN * X_S; d/dbeta_I = BETA_SIGN d/dX_S
        for b in range(3):
            d1 = box.deriv(poly, bt, b)
            if not d1:
                continue
            for a in range(3):
                d2 = box.deriv(d1, g, a)
                if not d2:
                    continue
                P = P_poly(box, a, b)
                box.add(out, box.mul(P, d2), s)
    # clear denominators later; keep Fractions
    return {k: v for k, v in out.items() if v}


def integerize(poly):
    from math import lcm
    den = 1
    for v in poly.values():
        if isinstance(v, Fraction):
            den = lcm(den, v.denominator)
    return {k: int(v * den) for k, v in poly.items()}


# ---------------- invariant spanning set by letter multisets
def multisets(box, ell, letters=None):
    """Letter multisets (sorted tuples) of size ell and total weight exactly box."""
    letters = [x for x in (letters or range(ALG.n)) if fits(ALG.w[x], box)]
    out = []
    W = [ALG.w[x] for x in letters]

    def rec(start, cur, rem, left):
        if left == 0:
            if not any(rem):
                out.append(tuple(cur))
            return
        for i in range(start, len(letters)):
            w = W[i]
            if fits(w, rem):
                cur.append(letters[i])
                rec(i, cur, tuple(r - x for r, x in zip(rem, w)), left - 1)
                cur.pop()

    rec(0, [], tuple(box), ell)
    return out


def pairings(items):
    """Set partitions of a list into blocks of size 2, plus one block of size 3 if odd length."""
    n = len(items)
    if n == 0:
        yield ()
        return
    if n % 2:
        for tri in combinations(range(n), 3):
            rest = [items[i] for i in range(n) if i not in tri]
            for p in pairings(rest):
                yield (tuple(items[i] for i in tri),) + p
        return
    first = items[0]
    for j in range(1, n):
        rest = items[1:j] + items[j + 1:]
        for p in pairings(rest):
            yield ((first, items[j]),) + p


def invariant_basis(bx, ell, p=P1, sector=None):
    """Independent products of traces spanning SU(2) invariants of charge `sector` (default bx.box)
    with ell letters, evaluated in the packing of bx.  Returns (list of (words, value), span)."""
    span = rank_mod.SpanP(p)
    basis = []
    sector = bx.box if sector is None else tuple(sector)
    for ms in multisets(sector, ell, bx.letters):
        seen = set()
        for part in pairings(list(ms)):
            key = tuple(sorted(part))
            if key in seen:
                continue
            seen.add(key)
            words = part
            if len(words) and len(words[0]) == 3:
                cands = [words, ((words[0][0], words[0][2], words[0][1]),) + words[1:]]
            else:
                cands = [words]
            for ws in cands:
                v = bx.product(ws)
                if v and span.add(v):
                    basis.append((ws, v))
    return basis, span


# ---------------- Q_0 as an odd derivation on component polynomials
def entry_poly(bx, x, i, j):
    """(i,j) entry of traceless letter x as poly."""
    if (i, j) == (1, 1):
        return {k: -v for k, v in bx.monomial([(x, 0)]).items()}
    return bx.monomial([(x, ENTRY[i, j])])


def Q0_on_component(bx, x, a):
    i, j = {0: (0, 0), 1: (0, 1), 2: (1, 0)}[a]
    out = {}
    for c, (A, B) in ALG.Q[x]:
        for k in range(2):
            bx.add(out, bx.mul(entry_poly(bx, A, i, k), entry_poly(bx, B, k, j)), c)
    return out


def Q0_poly(bx, poly):
    out = {}
    for x in bx.letters:
        for a in range(3):
            d = bx.deriv(poly, x, a)
            if d:
                q = _Q0c(bx, x, a)
                if q:
                    bx.add(out, bx.mul(q, d))
    return out


@cache
def _Q0c(bx, x, a):
    return Q0_on_component(bx, x, a)


# ---------------- full superfield one-loop fan on derivative-free spokes (LLC Thm b-00088, n=1, m=0)
#   Q_1 = int d^3theta  P_{a1 a2}(d_1C(theta), d_2C(theta))  delta/delta C^{a1}(theta) delta/delta C^{a2}(theta)
#   C(theta) = sum_S theta^S X_S ;  delta F/delta C(theta) = sum_S theta^{S^c} sigma(S) dF/dX_S,
#   sigma(S) = eps(S,S^c) (-1)^{(1+|S|)(3-|S|)}   (from dF = int d^3theta dC(theta) dF/dC(theta)).
SUBSETS = [(), (1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]


def theta_poly(S):
    m = 0
    for i in S:
        m |= 1 << (i - 1)
    # theta^S in increasing order is the packed order -> sign +1
    return {m: 1} if S is not None else {}


def eps_sort(A, B):
    inv = sum(1 for a in A for b in B if a > b)
    return -1 if inv & 1 else 1


def sigma(S):
    Sc = tuple(i for i in (1, 2, 3) if i not in S)
    return eps_sort(S, Sc) * (-1 if ((1 + len(S)) * (3 - len(S))) & 1 else 1)


def func_deriv(bx, poly, a, conv=sigma):
    """delta/delta C^a(theta) on a poly (derivative-free letters)."""
    out = {}
    for S in SUBSETS:
        key = (0, 0, S)
        if key not in KEYIDX:
            continue  # constant ghost is not a letter
        x = KEYIDX[key]
        if x not in bx.letters:
            continue
        d = bx.deriv(poly, x, a)
        if not d:
            continue
        Sc = tuple(i for i in (1, 2, 3) if i not in S)
        bx.add(out, bx.mul(theta_poly(Sc), d), conv(S))
    return out


def superfield_comp(bx, jet, A):
    """Component A of the superfield coefficient of z^jet: sum_S theta^S X_{jet,S}."""
    out = {}
    for S in SUBSETS:
        key = jet + (S,)
        if key not in KEYIDX or KEYIDX[key] not in bx.letters:
            continue
        bx.add(out, bx.mul(theta_poly(S), bx.monomial([(KEYIDX[key], A)])))
    return out


def P_super(bx, a, b):
    K = K_tensor()
    out = {}
    for A in range(3):
        u = superfield_comp(bx, (1, 0), A)
        for B in range(3):
            k = K.get((a, b, A, B), 0) + K.get((a, b, B, A), 0)
            if k:
                v = superfield_comp(bx, (0, 1), B)
                bx.add(out, bx.mul(u, v), k)
    return out


def berezin(bx, poly):
    out = {}
    for k, c in poly.items():
        if k & 7 == 7:
            out[k ^ 7] = out.get(k ^ 7, 0) + c
    return {k: v for k, v in out.items() if v}


def Q1(bx, poly, conv=sigma):
    """Full one-loop fan on a polynomial in derivative-free letters."""
    out = {}
    for b in range(3):
        d2 = func_deriv(bx, poly, b, conv)
        if not d2:
            continue
        for a in range(3):
            d12 = func_deriv(bx, d2, a, conv)
            if not d12:
                continue
            bx.add(out, berezin(bx, bx.mul(_Psuper(bx, a, b), d12)))
    return out


@cache
def _Psuper(bx, a, b):
    return P_super(bx, a, b)


# ---------------- exact mod-p ranks on invariant subspaces via witness columns
# If span(basis of C_l) is echelonized by SpanP, restriction to its pivot columns is injective on C_l.
# Any family of vectors lying in C_l therefore has the same rank as its restriction (dense, d_l columns).
def witness_columns(span):
    return sorted(span.piv)


def restricted_rank(vectors, columns, p, extra=None):
    """rank mod p of vectors restricted to columns (flint nmod_mat); extra: list of vectors appended."""
    sys.path.insert(0, "/Users/libotao/Library/Python/3.13/lib/python/site-packages")
    import flint
    col = {c: i for i, c in enumerate(columns)}
    vecs = list(vectors) + list(extra or [])
    M = flint.nmod_mat(len(vecs), len(columns), p)
    for i, v in enumerate(vecs):
        for k, c in v.items():
            j = col.get(k)
            if j is not None:
                M[i, j] = c % p
    return M.rank()


# ---------------- gl(3)_theta and sl(2)_z actions on letters (even derivations), from vector fields on C^{2|3}
def theta_vf_on_monomial(i, j, S):
    """theta^i d/dtheta^j (theta^S) = sign * theta^{S'}; returns (sign, S') or (0, None)."""
    if j not in S:
        return 0, None
    pos = S.index(j)
    sign = -1 if pos & 1 else 1           # left derivative passes pos odd thetas
    rest = tuple(x for x in S if x != j)
    if i in rest:
        return 0, None
    new = tuple(sorted(rest + (i,)))
    inv = sum(1 for x in rest if x < i)   # move theta^i from front to sorted place
    sign *= -1 if inv & 1 else 1
    return sign, new


def letter_action(kind, i, j):
    """Linear map on letters x -> list of (coeff, y): induced by C -> V.C with V a vector field.
    V.C = sum_A V(e_A) X_A ; the transformed coefficient of e_B is sum_A c_{AB} X_A, so X_B -> sum_A c_{AB} X_A."""
    out = {}
    for A, key in enumerate(KEYS):
        a, b, S = key
        if kind == "theta":
            s, S2 = theta_vf_on_monomial(i, j, S)
            if s:
                tgt = (a, b, S2)
                if tgt in KEYIDX:
                    out.setdefault(KEYIDX[tgt], []).append((s, A))
        else:  # z_i d/dz_j on z^(a,b), i,j in {0,1}
            m = [a, b]
            if m[j] == 0:
                continue
            c = m[j]
            m[j] -= 1
            m[i] += 1
            tgt = (m[0], m[1], S)
            if tgt in KEYIDX:
                out.setdefault(KEYIDX[tgt], []).append((c, A))
    return out


def apply_derivation(bx, poly, action):
    """Even derivation on component polynomials: component (y,a) -> sum c (x,a)."""
    out = {}
    for y, terms in action.items():
        if y not in bx.letters:
            continue
        for a in range(3):
            d = bx.deriv(poly, y, a)
            if not d:
                continue
            for c, x in terms:
                if x not in bx.letters:
                    continue
                bx.add(out, bx.mul(bx.monomial([(x, a)]), d), c)
    return out
