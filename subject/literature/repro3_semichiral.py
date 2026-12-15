#!/usr/bin/env python3
"""Semi-chiral SU(2) (holomorphic BF on C^2): Q~_0, Q~_1, Q~_2 from the superfield fan kernel with one odd coordinate.

arXiv:2306.01039 rows 12, 17, 18, 19, 20, 21 (and the Q_n structure of (74)-(76)).
Engine: the superfield formula of subject/physics/bps/n4su2.py (LLC eq-sum-N4) with the number NT of odd coordinates as a
parameter; fan weights from htk.fan_moments.fan_endpoint_moment.  Validation: NT = 3 with the n4su2 colour data reproduces
n4su2.Q0 and n4su2.Qn (n = 1, 2) on sample monomials.  Semi-chiral theory: NT = 1, C^A(theta) = x0^A + theta x1^A with
x0 = c/2 (so that Q~_0 c = (1/2)[c,c], Q~_0 b = [c,b] up to the b normalization) and x1 proportional to b; compact basis f^A_BC = eps_ABC,
metric delta.  Letters x^A_{J,(p,q)} = d_1^p d_2^q of the theta^J component.
"""
import itertools
import random
import sys
sys.dont_write_bytecode = True
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

from htk.fan_moments import fan_endpoint_moment

CHK = {}
OUT = []


def out(s):
    OUT.append(s)


JM = 16


def pc(J):
    return bin(J).count('1')


def tbits(J, NT):
    return [i for i in range(NT) if (J >> i) & 1]


def tsgn(K, L, NT):
    if K & L:
        return 0
    inv = sum(1 for k in tbits(K, NT) for l in tbits(L, NT) if k > l)
    return -1 if inv & 1 else 1


class Engine:
    def __init__(self, NT, FST, G, GI):
        self.NT = NT
        self.FULL = (1 << NT) - 1
        self.FST, self.G, self.GI = FST, G, GI
        self.NC = len(FST)
        NC = self.NC
        self.CL = [[[sum(G[A][D] * FST[D][B][C] for D in range(NC)) for C in range(NC)] for B in range(NC)] for A in range(NC)]
        self.COLOUR = {n: self._colour_table(n) for n in (1, 2)}
        self.SIGMA = [self._sigma(J) for J in range(1 << NT)]
        self._q0c = {}
        self._qnc = {}
        self._jt = {}

    # letters
    def lid(self, J, p, q, col):
        return ((J * JM + p) * JM + q) * self.NC + col

    def dec(self, x):
        col = x % self.NC
        x //= self.NC
        q = x % JM
        x //= JM
        p = x % JM
        J = x // JM
        return J, p, q, col

    def par(self, x):
        return (1 + pc(self.dec(x)[0])) & 1

    def ksort(self, seq):
        seq = list(seq)
        s = 1
        for i in range(1, len(seq)):
            x = seq[i]
            px = self.par(x)
            j = i - 1
            while j >= 0 and seq[j] > x:
                if px and self.par(seq[j]):
                    s = -s
                seq[j + 1] = seq[j]
                j -= 1
            seq[j + 1] = x
        for i in range(1, len(seq)):
            if seq[i] == seq[i - 1] and self.par(seq[i]):
                return 0, None
        return s, tuple(seq)

    # colour
    def _colour_table(self, n):
        NC, GI, CL = self.NC, self.GI, self.CL
        low = {}
        for As in itertools.product(range(NC), repeat=n + 1):
            for D in range(NC):
                vec = {R: F(CL[As[0]][D][R]) for R in range(NC) if CL[As[0]][D][R]}
                for j in range(1, n + 1):
                    nv = {}
                    for R, a in vec.items():
                        for Rp in range(NC):
                            gi = GI[R][Rp]
                            if not gi:
                                continue
                            for R2 in range(NC):
                                v = CL[As[j]][Rp][R2]
                                if v:
                                    nv[R2] = nv.get(R2, 0) + a * gi * v
                    vec = {k: v for k, v in nv.items() if v}
                for E, v in vec.items():
                    low.setdefault(As, []).append((D, E, v))
        tab = {}
        for Bs in itertools.product(range(NC), repeat=n + 1):
            acc = {}
            for As in itertools.product(range(NC), repeat=n + 1):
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

    # functional derivative signs
    def _gmul(self, a, b):
        res = {}
        for ma, ca in a.items():
            for mb, cb in b.items():
                if set(ma) & set(mb):
                    continue
                seq = list(ma) + list(mb)
                inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
                key = tuple(sorted(seq))
                res[key] = res.get(key, 0) + (-1) ** inv * ca * cb
        return {k: v for k, v in res.items() if v}

    def _sigma(self, J):
        NT = self.NT
        delta = {(): 1}
        for i in range(NT):
            delta = self._gmul(delta, {(i,): 1, (NT + i,): -1})
        Jc = self.FULL ^ J
        eps = {tuple(NT + i for i in tbits(Jc, NT)): tsgn(Jc, J, NT)}
        prod_ = self._gmul(eps, delta)
        res = {}
        for m, c in prod_.items():
            if set(range(NT, 2 * NT)) <= set(m):
                A = tuple(i for i in m if i < NT)
                res[A] = res.get(A, 0) + c * (-1) ** (NT * len(A))
        assert len(res) == 1 and list(res) == [tuple(tbits(Jc, NT))], (J, res)
        return list(res.values())[0]

    # Q~_0
    def q0_letter(self, x):
        r = self._q0c.get(x)
        if r is not None:
            return r
        NT, FST = self.NT, self.FST
        J, p, q, A = self.dec(x)
        out_ = {}
        s0 = -1 if pc(J) & 1 else 1
        for K in range(1 << NT):
            if K & ~J:
                continue
            L = J ^ K
            sKL = tsgn(K, L, NT) * (-1 if ((1 + pc(K)) * pc(L)) & 1 else 1)
            for p1 in range(p + 1):
                for q1 in range(q + 1):
                    cb = comb(p, p1) * comb(q, q1)
                    for B in range(self.NC):
                        for C in range(self.NC):
                            f = FST[A][B][C]
                            if not f:
                                continue
                            y1 = self.lid(K, p1, q1, B)
                            y2 = self.lid(L, p - p1, q - q1, C)
                            s, key = self.ksort((y1, y2))
                            if s:
                                padd(out_, key, s0 * sKL * cb * f * s)
        self._q0c[x] = out_
        return out_

    def q0_mono(self, m):
        out_ = {}
        sp_ = 1
        for i, x in enumerate(m):
            for pair, c in self.q0_letter(x).items():
                s, key = self.ksort(m[:i] + pair + m[i + 1:])
                if s:
                    padd(out_, key, sp_ * s * c)
            if self.par(x):
                sp_ = -sp_
        return out_

    # Q~_n
    def jet_table(self, n, jets):
        key0 = (n, jets)
        r = self._jt.get(key0)
        if r is not None:
            return r
        res = {}
        norm = F(1, factorial(n) ** 3 * (n + 1))
        P = sum(p for p, _ in jets)
        Q = sum(q for _, q in jets)
        choices = [[(ap, am) for ap in range(p + 1) for am in range(q + 1)] for (p, q) in jets]
        for k in range(n + 1):
            ck = comb(n, k) * (-1) ** (n - k)
            for splits in itertools.product(*choices):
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
        r = tuple((c, j1, j2) for (j1, j2), c in res.items() if c)
        self._jt[key0] = r
        return r

    def qn_mono(self, m, n):
        key0 = (m, n)
        r = self._qnc.get(key0)
        if r is not None:
            return r
        NT, FULL = self.NT, self.FULL
        Y = len(m)
        out_ = {}
        dm = [self.dec(x) for x in m]
        par = [self.par(x) for x in m]
        ctab_n = self.COLOUR[n]
        for S in itertools.combinations(range(Y), n + 1):
            Ks = [FULL ^ dm[s][0] for s in S]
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
                nodd = sum(par[t] for t in range(s) if t not in Sset)
                if (pc(Ks[idx]) * nodd) & 1:
                    sign = -sign
                sign *= self.SIGMA[dm[s][0]]
                sign *= tsgn(acc, Ks[idx], NT)
                acc |= Ks[idx]
            rest = tuple(m[t] for t in range(Y) if t not in Sset)
            Kc = FULL ^ Ktot
            nK = pc(Ktot)
            sKc = tsgn(Kc, Ktot, NT)
            Ls = [L for L in range(1 << NT) if not (L & ~Kc)]
            letters = [dm[s] for s in S]
            for perm in itertools.permutations(range(n + 1)):
                cols = tuple(letters[perm[j]][3] for j in range(n + 1))
                ctab = ctab_n.get(cols)
                if not ctab:
                    continue
                jets = tuple((letters[perm[j]][1], letters[perm[j]][2]) for j in range(n + 1))
                jtab = self.jet_table(n, jets)
                for L in Ls:
                    M = Kc ^ L
                    sLM = tsgn(L, M, NT)
                    if ((1 + pc(L)) * pc(M)) & 1:
                        sLM = -sLM
                    if (nK * (pc(L) + pc(M))) & 1:
                        sLM = -sLM
                    sLM *= sKc * sign
                    for (D, E, cv) in ctab:
                        for (jc, j1, j2) in jtab:
                            y1 = self.lid(L, j1[0], j1[1], D)
                            y2 = self.lid(M, j2[0], j2[1], E)
                            s2, key = self.ksort((y1, y2) + rest)
                            if s2:
                                padd(out_, key, sLM * cv * jc * s2)
        self._qnc[key0] = out_
        return out_

    def apply(self, op, v):
        out_ = {}
        for mo, c in v.items():
            for k, x in op(mo).items():
                padd(out_, k, c * x)
        return out_

    def Q(self, v, n):
        if n == 0:
            return self.apply(self.q0_mono, v)
        return self.apply(lambda mo: self.qn_mono(mo, n), v)

    def mono(self, letters):
        s, key = self.ksort(letters)
        return {key: F(s)} if s else {}

    def mul(self, a, b):
        out_ = {}
        for ma, ca in a.items():
            for mb, cb in b.items():
                s, key = self.ksort(ma + mb)
                if s:
                    padd(out_, key, s * ca * cb)
        return out_


def padd(acc, key, c):
    v = acc.get(key, 0) + c
    if v:
        acc[key] = v
    else:
        acc.pop(key, None)


def lin(*terms):
    out_ = {}
    for c, v in terms:
        for k, x in v.items():
            padd(out_, k, c * x)
    return out_


# ------------------------------------------------------------------ validation against n4su2 (NT = 3, Chevalley sl2)
sys.path.insert(0, 'subject/physics/bps')
import n4su2 as N4      # noqa: E402

E3 = Engine(3, N4.FST, N4.G, N4.GI)
rng = random.Random(7)
okv = True
nval = 0
for trial in range(40):
    Y = rng.choice([2, 3, 3, 4])
    lets = tuple(E3.lid(rng.randrange(8), rng.randrange(3), rng.randrange(3), rng.randrange(3)) for _ in range(Y))
    v = E3.mono(lets)
    if not v:
        continue
    assert all(E3.lid(*E3.dec(x)) == N4.lid(*E3.dec(x)) for x in lets)
    for n in (0, 1, 2):
        if n >= Y:
            continue
        a = E3.Q(v, n)
        b = N4.Q0(v, rel=False) if n == 0 else N4.Qn(v, n)
        okv &= a == b
        nval += 1
CHK['engine = n4su2 at NT = 3'] = okv
out("(validation) generic engine at NT = 3 with the n4su2 colour data equals n4su2.Q0 (rel = False), n4su2.Qn (n = 1, 2) on %d random "
    "monomial/order pairs: %s" % (nval, okv))

# ------------------------------------------------------------------ semi-chiral engine (NT = 1), compact su(2)
EPS = [[[0] * 3 for _ in range(3)] for _ in range(3)]
for (a, b, c), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
    EPS[a][b][c] = s
DEL = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
S1 = Engine(1, EPS, DEL, DEL)


def c_(A, p=0, q=0):          # x0 letter (c up to the factor 2)
    return S1.lid(0, p, q, A)


def b_(A, p=0, q=0):          # x1 letter (b up to normalization)
    return S1.lid(1, p, q, A)


def M(*ls):
    return S1.mono(tuple(ls))


# Q~_0 normalization: Q~_0 x0 = eps x0 x0, i.e. Q~_0 c = (1/2) eps c c for c = 2 x0
q0c = S1.Q(M(c_(0)), 0)
q0b = S1.Q(M(b_(0)), 0)
okq0 = all(S1.Q(M(c_(A)), 0) == lin(*[(EPS[A][B][C], M(c_(B), c_(C))) for B in range(3) for C in range(3) if EPS[A][B][C]])
           and S1.Q(M(b_(A)), 0) == lin(*[(2 * EPS[A][B][C], M(c_(B), b_(C))) for B in range(3) for C in range(3) if EPS[A][B][C]])
           for A in range(3))
CHK['Q~_0 normalization'] = okq0
out("(normalization) Q~_0 x0^A = eps_ABC x0^B x0^C and Q~_0 x1^A = 2 eps_ABC x0^B x1^C: %s; with c = x0/mu, b = x1/nu this is "
    "2 mu x (Q_0 c = (1/2)[c,c], Q_0 b = [c,b]) of (37), so Q_n(paper) = a lam^n Q~_n with a mu = 1/2" % okq0)
out("(normalization) Q~_0 x0^1 = %s ; Q~_0 x1^1 = %s (keys: sorted letter ids)" % (
    {tuple(S1.dec(x) for x in k): str(v) for k, v in q0c.items()}, {tuple(S1.dec(x) for x in k): str(v) for k, v in q0b.items()}))


# contraction d.X d.Y := d_1 X d_2 Y - d_2 X d_1 Y (eps^{12} = +1 reading); the paper's d_a X d^a Y is s times this, s = +-1
def dot(kind1, A, kind2, B, base1=(0, 0), base2=(0, 0)):
    L1 = c_ if kind1 == 'c' else b_
    L2 = c_ if kind2 == 'c' else b_
    return lin((1, M(L1(A, base1[0] + 1, base1[1]), L2(B, base2[0], base2[1] + 1))),
               (-1, M(L1(A, base1[0], base1[1] + 1), L2(B, base2[0] + 1, base2[1]))))


def proportional(v, w):
    """v = lam w for a single rational lam (both nonzero) -> lam, else None."""
    if not v or not w or set(v) != set(w):
        return None
    lams = {v[k] / w[k] for k in v}
    return lams.pop() if len(lams) == 1 else None


# ------------------------------------------------------------------ rows 18, 19: (C.3), (C.4) (= (186), (187))
lam3 = {}
lam4 = {}
ok3 = ok4 = True
for A in range(3):
    for B in range(3):
        got = S1.Q(M(b_(A), b_(B)), 1)
        # (C.3): d b_A . d c_B + d b_B . d c_A - 2 delta_AB d b_C . d c_C   (c letters here are x0)
        tgt = lin((1, dot('b', A, 'c', B)), (1, dot('b', B, 'c', A)),
                  *[(-2 if A == B else 0, dot('b', C, 'c', C)) for C in range(3)])
        lam3[(A, B)] = proportional(got, tgt)
        got4 = S1.Q(M(b_(A), c_(B)), 1)
        tgt4 = lin((-1, dot('c', A, 'c', B)), *[((1 if A == B else 0), dot('c', D, 'c', D)) for D in range(3)])
        lam4[(A, B)] = proportional(got4, tgt4)
l3 = set(lam3.values())
l4 = set(lam4.values())
ok3 = len(l3) == 1 and None not in l3
ok4 = len(l4) == 1 and None not in l4
CHK['18 (C.3)'] = ok3
CHK['19 (C.4)'] = ok4
k3 = l3.pop() if ok3 else None
k4 = l4.pop() if ok4 else None
# paper fields b = x1/nu, c = x0/mu, Q_n = a lam^n Q~_n: Q_1(b b) = (a lam mu/nu) k3 (C.3), Q_1(b c) = (a lam mu/nu) k4 (C.4);
# so (C.3) and (C.4) hold with one normalization of Q_1 iff k3 = k4, for every mu, nu.
CHK['18/19 common constant'] = ok3 and ok4 and k3 == k4
out("(rows 18, 19) Q~_1(x1_A x1_B) = k3 x (C.3) for all A, B: %s (k3 = %s); Q~_1(x1_A x0_B) = k4 x (C.4) for all A, B: %s (k4 = %s); "
    "k3 = k4: %s, so (C.3) and (C.4) hold with one common normalization of Q_1 (any field normalizations b = x1/nu, c = x0/mu)"
    % (ok3, k3, ok4, k4, ok3 and ok4 and k3 == k4))
# Tr b^2 (71): Q_1(b_A b_A) = -4 d b . d c = -4 d_a(b_C d^a c_C) (d_a d^a = 0)
gTr = S1.Q(lin(*[(1, M(b_(A), b_(A))) for A in range(3)]), 1)
tTr = lin(*[(-4, dot('b', C, 'c', C)) for C in range(3)])
lamTr = proportional(gTr, tTr)
CHK['18 (71)'] = lamTr == k3
out("(row 18) (71): Q~_1(b_A b_A) = %s x (-4 d b_C . d c_C) = k3 x (-4) d_a(b_C d^a c_C), since d_a d^a = 0: %s" % (lamTr, lamTr == k3))

# ------------------------------------------------------------------ row 20: (C.6), (C.7) (= (188)-(190))


def dtot(v, a):
    """total derivative d_1 (a = 0) or d_2 (a = 1): even derivation on letters."""
    out_ = {}
    for mo, c in v.items():
        for i, x in enumerate(mo):
            J, p, q, col = S1.dec(x)
            y = S1.lid(J, p + (a == 0), q + (a == 1), col)
            s, key = S1.ksort(mo[:i] + (y,) + mo[i + 1:])
            if s:
                padd(out_, key, s * c)
    return out_


def dpow(v, n1, n2):
    for _ in range(n1):
        v = dtot(v, 0)
    for _ in range(n2):
        v = dtot(v, 1)
    return v


def G_struct(A, B, n1, n2, m1, m2, kind='c'):
    """sum_{C,D} eps_ADE eps_BCE G(c_C, c_D)/(m1+m2+2) of (C.6) (kind 'c'), or K(b_C,b_D,c_C,c_D)/(m1+m2+2) of (C.7) (kind 'b')."""
    terms = []
    for C in range(3):
        for D in range(3):
            w = sum(EPS[A][D][E] * EPS[B][C][E] for E in range(3))
            if not w:
                continue
            for kk in range(m1 + 1):
                for ll in range(m2 + 1):
                    cf = F(comb(m1, kk) * comb(m2, ll), kk + ll + 1) * w / (m1 + m2 + 2)
                    u1, u2 = (m1 - kk + 1, m2 - ll), (m1 - kk, m2 - ll + 1)
                    v1, v2 = (n1 + kk, n2 + ll + 1), (n1 + kk + 1, n2 + ll)
                    if kind == 'c':
                        terms += [(cf, M(c_(C, *u1), c_(D, *v1))), (-cf, M(c_(C, *u2), c_(D, *v2)))]
                    else:
                        terms += [(cf, M(c_(C, *u1), b_(D, *v1))), (-cf, M(c_(C, *u2), b_(D, *v2))),
                                  (-cf, M(b_(C, *u1), c_(D, *v1))), (cf, M(b_(C, *u2), c_(D, *v2)))]
    return lin(*terms)


def F_struct(A, B, n1, n2, m1, m2):
    return lin((1, M(c_(A, n1 + 1, n2), c_(B, m1, m2 + 1))), (-1, M(c_(A, n1, n2 + 1), c_(B, m1 + 1, m2))))


def leibniz(A, B, n1, n2, m1, m2, kind='c'):
    """sum_{j <= n} binom(n, j) (-1)^{|j|} d^{n-j} [C~_1 x printed formula at n = 0, m + j]  (d^n x d^m y = sum binom (-1)^j d^{n-j}(x d^{m+j} y))."""
    terms = []
    for j1 in range(n1 + 1):
        for j2 in range(n2 + 1):
            base = G_struct(A, B, 0, 0, m1 + j1, m2 + j2, kind)
            terms.append(((-1) ** (j1 + j2) * comb(n1, j1) * comb(n2, j2), dpow(base, n1 - j1, n2 - j2)))
    return lin(*terms)


g11 = S1.Q(M(b_(0), c_(0)), 1)
(kk_, sgn_), = M(c_(1, 1, 0), c_(1, 0, 1)).items()
C1t = g11.get(kk_, 0) * sgn_          # coefficient of d_1 c_2 d_2 c_2 in Q~_1(x1_1 x0_1): C~_1
(kk2_, sgn2_), = M(c_(0, 1, 0), c_(0, 0, 1)).items()
C2t = g11.get(kk2_, 0) * sgn2_        # coefficient of d_1 c_1 d_2 c_1: C~_2
pairs = [(A, B) for A in range(3) for B in range(3)]
cnt = {'n0': [0, 0], 'n_printed': [0, 0], 'n_leibniz': [0, 0]}
cntK = {'n0': [0, 0], 'n_printed': [0, 0], 'n_leibniz': [0, 0]}
for kind, lim, tab in (('c', 3, cnt), ('b', 2, cntK)):
    for n1, n2, m1, m2 in itertools.product(range(lim), repeat=4):
        if n1 + n2 + m1 + m2 > 4:
            continue
        for A, B in pairs:
            got = S1.Q(M(b_(A, n1, n2), (c_ if kind == 'c' else b_)(B, m1, m2)), 1)
            pr = lin((C1t, G_struct(A, B, n1, n2, m1, m2, kind)))
            if kind == 'c':
                pr = lin((1, pr), (-C2t, F_struct(A, B, n1, n2, m1, m2)))
            if n1 + n2 == 0:
                tab['n0'][0] += 1
                tab['n0'][1] += got == pr
            else:
                tab['n_printed'][0] += 1
                tab['n_printed'][1] += got == pr
                tab['n_leibniz'][0] += 1
                tab['n_leibniz'][1] += got == lin((C1t, leibniz(A, B, n1, n2, m1, m2, kind)))
# translation covariance of the engine Q~_1 on all bilinears with <= 2 derivatives
okT = True
for n1, n2, m1, m2 in itertools.product(range(2), repeat=4):
    for (A, B) in ((0, 0), (0, 1)):
        for mk in (M(b_(A, n1, n2), c_(B, m1, m2)), M(b_(A, n1, n2), b_(B, m1, m2))):
            for a_ in (0, 1):
                okT &= S1.Q(dtot(mk, a_), 1) == dtot(S1.Q(mk, 1), a_)
# printed G is not translation covariant: Q(d1 b d1 c) + Q(b d1^2 c) - d1 Q(b d1 c) with the printed formula
viol = lin((1, G_struct(0, 0, 1, 0, 1, 0)), (1, G_struct(0, 0, 0, 0, 2, 0)), (-1, dtot(G_struct(0, 0, 0, 0, 1, 0), 0)))
(kv, sv), = M(c_(1, 2, 0), c_(1, 1, 1)).items()
printed_c = G_struct(0, 0, 1, 0, 1, 0).get(kv, 0) * sv            # coefficient of d1^2 c_2 d1 d2 c_2, in units of C_1 (P = 1)
computed_c = S1.Q(M(b_(0, 1, 0), c_(0, 1, 0)), 1).get(kv, 0) * sv / C1t
viol_c = viol.get(kv, 0) * sv
ok_n0 = cnt['n0'][0] == cnt['n0'][1] and cntK['n0'][0] == cntK['n0'][1]
ok_lb = cnt['n_leibniz'][0] == cnt['n_leibniz'][1] and cntK['n_leibniz'][0] == cntK['n_leibniz'][1]
CHK['20 (C.6),(C.7) at n=0, C_2=0, prefactor C_1'] = ok_n0 and C2t == 0
CHK['20 engine translation covariant'] = okT
CHK['20 n != 0: engine = Leibniz form'] = ok_lb
CHK['20 n != 0: printed G not translation covariant (recorded)'] = viol != {}
out("(row 20) C~_1 = %s, C~_2 = %s (coefficients of d_1c_2 d_2c_2, d_1c_1 d_2c_1 in Q~_1(x1_1 x0_1); (C.5)); with prefactor C_1 eps_ADE eps_BCE/(m1+m2+2) "
    "and C_2 = 0: (C.6) exact at n = 0 (%d/%d cases, |m| <= 4, all A, B); (C.7) at n = 0 (%d/%d cases, m1, m2 <= 1)" % (
        C1t, C2t, cnt['n0'][1], cnt['n0'][0], cntK['n0'][1], cntK['n0'][0]))
out("(row 20) prefactor: at n = m = 0 (C.6) must reduce to (C.5), which fixes C_1 x eps eps/(m1+m2+2) x G; the printed 2 C_1 (MAP reading) "
    "or C_1/2 (stacked-fraction reading) gives 2x or 1/2x (C.5)")
out("(row 20) n != 0: engine Q~_1 commutes with d_1, d_2 on all bilinears <= 2 derivatives: %s; printed (C.6) fails in %d/%d cases, (C.7) in %d/%d; "
    "engine = sum_{j<=n} binom(n,j)(-1)^|j| d^{n-j}[(C.6), (C.7) at n = 0, m+j] in %d/%d (C.6) and %d/%d (C.7) cases; printed G violates [Q_1, d_1] = 0: "
    "coefficient of d1^2 c_2 d1d2 c_2 in G(d1 b, d1 c) + G(b, d1^2 c) - d1 G(b, d1 c) = %s (A = B = 1); "
    "coefficient of d1^2 c_D d1d2 c_D in Q_1(d1 b_1 d1 c_1): printed %s C_1, computed %s C_1 (FAIL recorded)" % (
        okT, cnt['n_printed'][0] - cnt['n_printed'][1], cnt['n_printed'][0],
        cntK['n_printed'][0] - cntK['n_printed'][1], cntK['n_printed'][0],
        cnt['n_leibniz'][1], cnt['n_leibniz'][0], cntK['n_leibniz'][1], cntK['n_leibniz'][0], viol_c, printed_c, computed_c))
# C_1 = -2 from (C.4): Q_1(b_A c_B) = a (C.4 in the engine contraction d.X d.Y), paper (C.4) uses s d.X d.Y, s = eps^{12}
out("(row 20) C_1 = C~_1 x s with s the sign of d_aX d^aY = s(d_1X d_2Y - d_2X d_1Y) fixed by (C.4); C_1 = -2 <=> s = -1 (d^a = eps^{ab} d_b, eps^{12} = -1)")
# ------------------------------------------------------------------ row 17: (74)-(76) letter counting, all orders through n = 2
ok17 = True
samples = []
for nb in range(0, 4):
    for nc_ in range(0, 4):
        if nb + nc_ < 1 or nb + nc_ > 4:
            continue
        for trial in range(4):
            lets = [b_(rng.randrange(3), rng.randrange(2), rng.randrange(2)) for _ in range(nb)] + \
                   [c_(rng.randrange(3), rng.randrange(2), rng.randrange(2)) for _ in range(nc_)]
            v = M(*lets)
            if not v:
                continue
            J1 = sum(S1.dec(x)[1] for x in lets)
            J2 = sum(S1.dec(x)[2] for x in lets)
            for n in (1, 2):
                res = S1.Q(v, n)
                for k_, cval in res.items():
                    db = sum(1 for x in k_ if S1.dec(x)[0] == 1)
                    dc = len(k_) - db
                    j1 = sum(S1.dec(x)[1] for x in k_)
                    j2 = sum(S1.dec(x)[2] for x in k_)
                    # (74)-(76): an (n+1)-subset with k c-letters; k = 0: b^{n+1} -> b c; k = 1: b^n c -> c c; derivatives +n each
                    ok17 &= (j1, j2) == (J1 + n, J2 + n)
                    ok17 &= (db, dc) == (nb - n, nc_ + 1)
                if nb + nc_ < n + 1:
                    ok17 &= res == {}
                if nb < n:
                    ok17 &= res == {}
                samples.append((nb, nc_, n, len(res)))
CHK['17 (74)-(76)'] = ok17
out("(row 17) Q~_n (n = 1, 2) on random monomials with N_b, N_c <= 3: zero if N_b + N_c < n+1 or N_b < n; every output term has "
    "(N_b - n, N_c + 1) letters (b^{n+1} -> b c, b^n c -> c c) and derivative counts (J1 + n, J2 + n): %s (%d cases)" % (ok17, len(samples)))

# ------------------------------------------------------------------ MC through order 2 on samples: Q1 Q1 + Q0 Q2 + Q2 Q0 = 0
okmc = True
nmc = 0
for trial in range(12):
    nb = rng.choice([2, 3])
    lets = [b_(rng.randrange(3), rng.randrange(2), rng.randrange(2)) for _ in range(nb)] + [c_(rng.randrange(3), rng.randrange(2), 0)]
    v = M(*lets)
    if not v:
        continue
    lhs = lin((1, S1.Q(S1.Q(v, 1), 1)), (1, S1.Q(S1.Q(v, 2), 0)), (1, S1.Q(S1.Q(v, 0), 2)))
    okmc &= lhs == {}
    lhs1 = lin((1, S1.Q(S1.Q(v, 1), 0)), (1, S1.Q(S1.Q(v, 0), 1)))
    okmc &= lhs1 == {}
    nmc += 1
CHK['MC (73) n = 1, 2'] = okmc
out("(rows 20, 21) (73) on %d random monomials: {Q~_0, Q~_1} = 0 and Q~_1^2 + {Q~_0, Q~_2} = 0 exactly: %s" % (nmc, okmc))

# ------------------------------------------------------------------ row 12: (55) Q_1 S_a ~ d_a Tr(d c . d c), S_a = Tr b d_a c (eq. (50))
okS = True
lamS = []
for a_ in (0, 1):
    da = (1, 0) if a_ == 0 else (0, 1)
    S_a = lin(*[(1, M(b_(A), c_(A, *da))) for A in range(3)])
    got = S1.Q(S_a, 1)
    tgt = dtot(lin(*[(1, dot('c', C, 'c', C)) for C in range(3)]), a_)
    lam = proportional(got, tgt)
    okS &= lam is not None
    lamS.append(lam)
CHK['12 (55)'] = okS
out("(row 12) (55): Q~_1 S_a, S_a = b_A d_a c_A (Tr b d_a c up to -1/2), equals %s x d_a(d c_C . d c_C) for a = 1, 2: %s; "
    "(56): int v^a d_a X = -int (d_a v^a) X, zero for all X iff d_a v^a = 0" % (lamS, okS))

# ------------------------------------------------------------------ row 21: (C.8), (C.9) (= (191), (192))
import sympy as sp   # noqa: E402


def solve_lin(cols, rhs_v):
    keys = sorted(set(rhs_v).union(*[set(c) for c in cols]))
    if not keys:
        return 'undetermined'
    Mx = sp.Matrix([[sp.Rational(c.get(k, 0).numerator, c.get(k, 0).denominator) if c.get(k, 0) else 0 for c in cols] for k in keys])
    rhs = sp.Matrix([sp.Rational(rhs_v.get(k, 0).numerator, rhs_v.get(k, 0).denominator) if rhs_v.get(k, 0) else 0 for k in keys])
    try:
        sol, params = Mx.gauss_jordan_solve(rhs)
    except ValueError:
        return None
    x0 = sol[0]
    return 'ambiguous' if x0.free_symbols else x0


def exact_gens(kinds, tot):
    """Q~_0 of all two-letter monomials of the given kinds with total derivative tot, all colours."""
    gens = []
    for A in range(3):
        for B in range(3):
            for p1 in range(tot[0] + 1):
                for q1 in range(tot[1] + 1):
                    L1 = c_ if kinds[0] == 'c' else b_
                    L2 = c_ if kinds[1] == 'c' else b_
                    mo = M(L1(A, p1, q1), L2(B, tot[0] - p1, tot[1] - q1))
                    if mo:
                        gens.append(S1.Q(mo, 0))
    return gens


DD = (((2, 0), (0, 2), 1), ((1, 1), (1, 1), -2), ((0, 2), (2, 0), 1))   # d_a d_b X d^a d^b Y = X11 Y22 - 2 X12 Y12 + X22 Y11 (s^2 = 1)


# (C.8): O8 = b_A b_A b_B b_B, T8 = eps_ABC b_A d_a d_b b_B d^a d^b c_C
O8 = lin(*[(1, M(b_(A), b_(A), b_(B), b_(B))) for A in range(3) for B in range(3)])
T8 = lin(*[(EPS[A][B][C] * cf, M(b_(A), b_(B, *pb), c_(C, *pc_)))
           for A in range(3) for B in range(3) for C in range(3) if EPS[A][B][C] for (pb, pc_, cf) in DD])
X8a = solve_lin([T8] + exact_gens('bb', (2, 2)), S1.Q(O8, 2))
q0T8 = S1.Q(T8, 0)
X8b = solve_lin([q0T8], lin((-1, S1.Q(S1.Q(O8, 1), 1))))
# (C.9): O9 = b_A b_A (d c_B . d c_B), T9 = eps_ABC d_a c_A d^a (d1^2 c_B d2^2 c_C - d1 d2 c_B d1 d2 c_C); one s on each side
O9 = lin(*[(1, S1.mul(M(b_(A), b_(A)), dot('c', B, 'c', B))) for A in range(3) for B in range(3)])
T9 = {}
for A in range(3):
    for B in range(3):
        for C in range(3):
            if not EPS[A][B][C]:
                continue
            for (pb, pc_, sg) in (((2, 0), (0, 2), 1), ((1, 1), (1, 1), -1)):
                inner = M(c_(B, *pb), c_(C, *pc_))
                # d_a c_A d^a(inner) -> d_1 c_A d_2(inner) - d_2 c_A d_1(inner)
                T9 = lin((1, T9), (EPS[A][B][C] * sg, S1.mul(M(c_(A, 1, 0)), dtot(inner, 1))),
                         (-EPS[A][B][C] * sg, S1.mul(M(c_(A, 0, 1)), dtot(inner, 0))))
gens9 = exact_gens('cc', (3, 3))
X9a = solve_lin([T9] + gens9, S1.Q(O9, 2))
T9exact = solve_lin(gens9, T9) is not None
X9chain = solve_lin([T9], S1.Q(O9, 2))
X8chain = solve_lin([T8], S1.Q(O8, 2))
q0T9 = S1.Q(T9, 0)
q11O9 = S1.Q(S1.Q(O9, 1), 1)
X9b = solve_lin([q0T9], lin((-1, q11O9)))
# paper units: X/C_1^2 = X~/(a_0 mu C~_1^2) = 2 X~/C~_1^2 (Q_0 c = (1/2)[c,c], Q_0 b = [c,b]; MC Q_1^2 + {Q_0,Q_2} = 0 gives a_2 a_0 = a_1^2)
r8 = None if X8b in (None, 'ambiguous') else 2 * X8b / sp.Integer(C1t) ** 2
r9 = None if X9chain in (None, 'ambiguous', 'undetermined') else 2 * X9chain / sp.Integer(C1t) ** 2
CHK['21 (C.8) rep-independent'] = X8a is not None and X8a == X8b and q0T8 != {}
CHK['21 (C.9) T9 Q0-exact, Q2(O9) Q0-exact'] = T9exact and solve_lin(gens9, S1.Q(O9, 2)) is not None
CHK['21 (C.8) printed 20/3 differs (recorded)'] = r8 is not None and r8 != sp.Rational(20, 3)
out("(row 21) (C.8): Q~_2(O8) = X~ T8 + Q~_0(b b, d1^2 d2^2): X~ = %s; chain level Q~_2(O8) = X~ T8: %s; from MC, X~ Q~_0(T8) = -Q~_1^2(O8): "
    "X~ = %s (Q~_0 T8 != 0, so X is independent of the Q_2 representative); X/C_1^2 = 2 X~/C~_1^2 = %s; printed 20/3 (ratio printed/computed %s; "
    "= 2^2, the square of the (C.6) prefactor ratio 2 C_1 / C_1, i.e. (C.8) follows from (C.6) with prefactor 2 C_1, not from (C.5)) (FAIL recorded)" % (X8a, X8chain, X8b, r8, None if r8 is None else sp.Rational(20, 3) / r8))
out("(row 21) (C.9): Q~_0 T9 = 0: %s; T9 in Q~_0(c c, d1^3 d2^3): %s; Q~_1^2 O9 = 0: %s; Q~_2(O9) in Q~_0(c c, d1^3 d2^3): %s; "
    "so (C.9) is zero in Q_0-cohomology and its coefficient depends on the Q_2 representative; engine chain level Q~_2(O9) = Y~ T9: Y~ = %s "
    "(Y/C_1^2 = %s; printed -10/9)" % (q0T9 == {}, T9exact, q11O9 == {}, solve_lin(gens9, S1.Q(O9, 2)) is not None, X9chain, r9))

for ln in OUT:
    print(ln)
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT semi-chiral SU(2): engine = n4su2 at NT = 3; rows 18, 19 (C.3), (C.4), (71) PASS; row 20 (C.6), (C.7) PASS at n = 0 "
      "(C_2 = 0, prefactor C_1), FAIL recorded for n != 0 (printed G not translation covariant); row 17 (74)-(76) PASS; "
      "row 12 (55) PASS; MC (73) n <= 2 PASS; row 21 (C.8) coefficient FAIL recorded, (C.9) Q_0-exact; replay %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
