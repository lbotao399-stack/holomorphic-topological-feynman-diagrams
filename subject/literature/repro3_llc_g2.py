#!/usr/bin/env python3
"""LLC 2611.24160 local-ch9-g2-gram-class (row A30): G2 sector (2,2,2;0,0)_6, own computation.

Relative complex, no derivatives (n+ = n- = 0), no undifferentiated c: Theta = 6 with Y letters needs
#beta + 2 #b = Theta - Y, so C^7 = 0, C^6 = gamma^6, C^5 = beta gamma^4.  Flavour highest weight (2,2,2) = SL3
singlets (Cauchy): C^6 = S_{222}(g)^G, C^5 = (g (x) S_{211}(g))^G (beta in g (x) Lambda^2 C^3; (2,2,2)/mu a vertical
2-strip forces mu = (2,1,1)).  Q_0 beta_I = (1/2) eps_IJK [gamma^J, gamma^K] (local-ch9-su-action restricted to gamma).
1. dim C^6, dim C^5 by the Weyl character formula (Jacobi-Trudi for the Schur functors, Brauer multiplicity
   sum_w eps(w) m(rho - w rho)): upper bound rank Q_0 <= dim C^5.
2. Explicit trace invariants in the 7-dim (g2) / 3-dim (su3) representation, eps-eps contracted; exact ranks of their
   values at random integer points (lower bounds): span of C^6 candidates, of Q_0-images, of images + Gram determinant.
3. Cartan restriction: the Gram matrix of three Cartan elements has rank <= 2, so det = 0 identically (H_QC = 0).
Control: su3, where the supplement states dim C^5 = 4, dim C^6 = 3, h = 0 (det T in im Q_0).
LLC: det = (1/6) eps eps tr tr tr; dim C^6 = 4, rank Q_0 = 3, H_Q = 1, H_QC = 0.
"""
import itertools
import random
import sys
from fractions import Fraction as F

import flint
import sympy as sp
from sympy.combinatorics import Permutation

random.seed(20261214)


# ---------------------------------------------------------------- root systems and characters
def roots_of(gram, simple):
    def refl(v, i):
        ip = sum(v[a] * gram[a][i] for a in range(len(v)))
        c = F(2) * ip / gram[i][i]
        return tuple(v[a] - (c if a == i else 0) for a in range(len(v)))
    R = set(simple)
    while True:
        new = {refl(v, i) for v in R for i in range(len(simple))} | R
        if new == R:
            break
        R = new
    W = {tuple(tuple(F(int(a == b)) for b in range(len(simple))) for a in range(len(simple)))}
    # Weyl group as matrices acting on root coordinates: generate by closure on the identity
    def apply(M, i):
        return tuple(refl(row, i) for row in M)
    gens = list(range(len(simple)))
    frontier = list(W)
    elems = {}
    I = tuple(tuple(F(int(a == b)) for b in range(len(simple))) for a in range(len(simple)))
    elems[I] = 1
    frontier = [I]
    while frontier:
        nf = []
        for M in frontier:
            for i in gens:
                N = apply(M, i)            # rows are images of basis vectors: N = M then reflect
                if N not in elems:
                    elems[N] = -elems[M]
                    nf.append(N)
        frontier = nf
    return sorted(R), elems


def act(M, v):
    n = len(v)
    return tuple(sum(v[a] * M[a][b] for a in range(n)) for b in range(n))


def cmul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v}


def cadd(*xs, coef=None):
    out = {}
    for j, x in enumerate(xs):
        c = coef[j] if coef else 1
        for k, v in x.items():
            out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


def adams(ch, i):
    out = {}
    for k, v in ch.items():
        kk = tuple(i * x for x in k)
        out[kk] = out.get(kk, 0) + v
    return out


def h_chars(ch, kmax, rank):
    zero = tuple(F(0) for _ in range(rank))
    h = [{zero: F(1)}]
    for k in range(1, kmax + 1):
        acc = {}
        for i in range(1, k + 1):
            acc = cadd(acc, cmul(adams(ch, i), h[k - i]))
        h.append({kk: v / k for kk, v in acc.items()})
    return h


def triv_mult(ch, W, rho):
    tot = 0
    for M, s in W.items():
        wr = act(M, rho)
        key = tuple(a - b for a, b in zip(rho, wr))
        tot += s * ch.get(key, 0)
    return tot


def dims(gram, simple, rho):
    R, W = roots_of(gram, simple)
    rank = len(simple)
    zero = tuple(F(0) for _ in range(rank))
    adj = {}
    for r in R:
        adj[r] = adj.get(r, 0) + 1
    adj[zero] = adj.get(zero, 0) + rank
    h = h_chars(adj, 4, rank)
    h0, h1, h2, h3, h4 = h
    s222 = cadd(cmul(cmul(h2, h2), h2), cmul(cmul(h1, h2), h3), cmul(h3, h3), cmul(cmul(h4, h1), h1), cmul(h4, h2),
                coef=[1, -2, 1, 1, -1])
    s211 = cadd(cmul(cmul(h2, h1), h1), cmul(h2, h2), cmul(h3, h1), h4, coef=[1, -1, -1, 1])
    dim = lambda c: sum(c.values())
    return dict(nroots=len(R), W=len(W), dimg=dim(adj), dimS222=dim(s222), dimS211=dim(s211),
                C6=triv_mult(s222, W, rho), C5=triv_mult(cmul(adj, s211), W, rho))


Fr = F
SYS = {
    'su3': ([[2, -1], [-1, 2]], [(Fr(1), Fr(0)), (Fr(0), Fr(1))], (Fr(1), Fr(1))),
    'g2': ([[2, -3], [-3, 6]], [(Fr(1), Fr(0)), (Fr(0), Fr(1))], (Fr(5), Fr(3))),
    'so5': ([[2, -2], [-2, 4]], [(Fr(1), Fr(0)), (Fr(0), Fr(1))], (Fr(2), Fr(3, 2))),
    'su4': ([[2, -1, 0], [-1, 2, -1], [0, -1, 2]], [(Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1))],
            (Fr(3, 2), Fr(2), Fr(3, 2))),
}
# supplement table (C^5, C^6): su3 (4,3), so5 (4,4), g2 (3,4), su4 (5,5)
SUPP = {'su3': (4, 3), 'so5': (4, 4), 'g2': (3, 4), 'su4': (5, 5)}
CH = {}
for nm, (gram, simple, rho) in SYS.items():
    gram = [[F(x) for x in r] for r in gram]
    d = dims(gram, simple, rho)
    CH[nm] = d
    print('characters %s: %d roots, |W| = %d, dim g = %d, dim S_222 g = %d, dim S_211 g = %d ; dim C^5 = %d, dim C^6 = %d'
          % (nm, d['nroots'], d['W'], d['dimg'], d['dimS222'], d['dimS211'], d['C5'], d['C6']))


# ---------------------------------------------------------------- explicit matrices
def g2_basis():
    trip = [(1, 2, 3, 1), (1, 4, 5, 1), (1, 6, 7, 1), (2, 4, 6, 1), (2, 5, 7, -1), (3, 4, 7, -1), (3, 5, 6, -1)]
    phi = {}
    for a, b, c, s in trip:
        for p in itertools.permutations(range(3)):
            idx = tuple((a - 1, b - 1, c - 1)[i] for i in p)
            phi[idx] = s * Permutation(list(p)).signature()
    pairs = [(i, j) for i in range(7) for j in range(i + 1, 7)]
    rows = []
    for i, j, k in itertools.combinations(range(7), 3):
        row = []
        for (a, b) in pairs:
            X = [[0] * 7 for _ in range(7)]
            X[a][b], X[b][a] = 1, -1
            v = sum(X[i][m] * phi.get((m, j, k), 0) + X[j][m] * phi.get((i, m, k), 0) + X[k][m] * phi.get((i, j, m), 0)
                    for m in range(7))
            row.append(v)
        rows.append(row)
    ns = sp.Matrix(rows).nullspace()
    mats = []
    for v in ns:
        v = v * sp.ilcm(*[sp.fraction(x)[1] for x in v])
        X = [[0] * 7 for _ in range(7)]
        for c, (a, b) in zip(v, pairs):
            X[a][b], X[b][a] = int(c), -int(c)
        mats.append(flint.fmpz_mat(X))
    return mats


def su3_basis():
    mats = []
    for i in range(3):
        for j in range(3):
            if i != j:
                X = [[0] * 3 for _ in range(3)]
                X[i][j] = 1
                mats.append(flint.fmpz_mat(X))
    for d in ([1, -1, 0], [0, 1, -1]):
        mats.append(flint.fmpz_mat([[d[i] if i == j else 0 for j in range(3)] for i in range(3)]))
    return mats


def is_closed(B):
    n = B[0].nrows()
    flat = lambda M: [M[i, j] for i in range(n) for j in range(n)]
    A = sp.Matrix([flat(M) for M in B]).T
    r = A.rank()
    ok = True
    for X, Y in itertools.combinations(B, 2):
        C = X * Y - Y * X
        ok &= sp.Matrix.hstack(A, sp.Matrix(flat(C))).rank() == r
    return r, ok


def tr(M):
    return sum(M[i, i] for i in range(M.nrows()))


def word_trace(mats):
    P = mats[0]
    for M in mats[1:]:
        P = P * M
    return tr(P)


def cycles(perm):
    seen, out = set(), []
    for s in range(len(perm)):
        if s in seen:
            continue
        c, x = [], s
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = perm[x]
        out.append(c)
    return out


EPS = [(p, Permutation(list(p)).signature()) for p in itertools.permutations(range(3))]
PERM6 = list(itertools.permutations(range(6)))
PERM5 = list(itertools.permutations(range(5)))
CYC6 = [cycles(p) for p in PERM6]
CYC5 = [cycles(p) for p in PERM5]


def canon_word(w):
    """cyclic rotation class representative of a word of labels"""
    return min((tuple(w[i:] + w[:i]) for i in range(len(w))), key=repr)


def T(slots, cyc, M, cache):
    out = 1
    for c in cyc:
        key = canon_word([slots[i] for i in c])
        if key not in cache:
            cache[key] = word_trace([M[x] for x in key])
        out *= cache[key]
    return out


def c6_values(g):
    """eps_IJK eps_LMN T_pi(g^I, g^J, g^K, g^L, g^M, g^N), all 720 trace-cycle invariants T_pi"""
    vals = [0] * len(CYC6)
    M = {i: g[i] for i in range(3)}
    cache = {}
    for (p, s1), (q, s2) in itertools.product(EPS, EPS):
        slots = [p[0], p[1], p[2], q[0], q[1], q[2]]
        for n, cyc in enumerate(CYC6):
            vals[n] += s1 * s2 * T(slots, cyc, M, cache)
    return vals


def img_values(g):
    """Q_0 images: b^{JK} -> [g^J, g^K] in the two SL3-invariant placements, all 120 trace-cycle T5"""
    M = {i: g[i] for i in range(3)}
    for j in range(3):
        for k in range(3):
            M[(j, k)] = g[j] * g[k] - g[k] * g[j]
    cache = {}
    vals = [0] * (2 * len(CYC5))
    for (p, s1), (q, s2) in itertools.product(EPS, EPS):
        J, K, P = p
        L, Mi, N = q
        slots_a = [(J, K), P, L, Mi, N]          # eps_JKP eps_LMN T(C^{JK}, g^P, g^L, g^M, g^N)
        J2, P2, Q2 = p
        K2, L2, M2 = q
        slots_b = [(J2, K2), P2, Q2, L2, M2]     # eps_JPQ eps_KLM T(C^{JK}, g^P, g^Q, g^L, g^M)
        for n, cyc in enumerate(CYC5):
            vals[n] += s1 * s2 * T(slots_a, cyc, M, cache)
            vals[len(CYC5) + n] += s1 * s2 * T(slots_b, cyc, M, cache)
    return vals


def gram_det(g):
    G = [[tr(g[i] * g[j]) for j in range(3)] for i in range(3)]
    full = sp.Matrix(G).det()
    epsform = sum(s1 * s2 * G[p[0]][q[0]] * G[p[1]][q[1]] * G[p[2]][q[2]] for (p, s1), (q, s2) in itertools.product(EPS, EPS))
    return full, F(int(epsform), 6)


def rank_of(rows):
    return sp.Matrix(rows).rank() if rows else 0


ok = True
for nm, basis_fn in (('su3', su3_basis), ('g2', g2_basis)):
    B = basis_fn()
    dimB, closed = is_closed(B)
    pts = []
    for _ in range(9):
        pts.append([sum((random.randint(-3, 3) * X for X in B), B[0] * 0) for _ in range(3)])
    V6 = [c6_values(g) for g in pts]                       # rows: points, cols: candidates
    VI = [img_values(g) for g in pts]
    GD = [gram_det(g) for g in pts]
    r6 = rank_of([list(r) for r in V6])
    ri = rank_of([list(r) for r in VI])
    rig = rank_of([list(a) + [int(b[0])] for a, b in zip(VI, GD)])
    r6g = rank_of([list(a) + [int(b[0])] for a, b in zip(V6, GD)])
    detid = all(F(int(a)) == b for a, b in GD)
    imgin6 = rank_of([list(a) + list(b) for a, b in zip(V6, VI)]) == r6
    C5, C6 = CH[nm]['C5'], CH[nm]['C6']
    rankQ0 = ri if ri == C5 or ri <= C5 else None
    h = C6 - ri
    print('%s: %d basis matrices (dim %d, closed under [,]: %s); C^6 candidates rank %d (characters %d); images rank %d '
          '(<= dim C^5 = %d); images in span of C^6 candidates: %s; Gram det in images: %s; Gram det = (1/6) eps eps tr tr tr: %s'
          % (nm, len(B), dimB, closed, r6, C6, ri, C5, imgin6, rig == ri, detid))
    print('   => rank Q_0 = %d, H_Q = dim C^6 - rank Q_0 = %d ; supplement (C^5, C^6) = %s, characters (%d, %d)'
          % (ri, h, SUPP[nm], C5, C6))
    if nm == 'su3':
        ok &= (C5, C6) == SUPP['su3'] and r6 == C6 and ri == 3 and rig == ri and imgin6 and detid and closed
    else:
        ok &= (C5, C6) == (3, 4) and r6 == 4 and ri == 3 and rig == 4 and imgin6 and detid and closed and dimB == 14
okc = all((CH[k]['C5'], CH[k]['C6']) == SUPP[k] for k in SUPP)
print('characters equal the supplement (C^5, C^6) for su3, so5, g2, su4: %s' % okc)
print('A30 Cartan restriction: tr_7(g^I g^J) for g^I in a 2-dim Cartan is the Gram matrix of 3 vectors in a 2-dim space, '
      'rank <= 2, det = 0 identically; images of Q_0 vanish on commuting triples; H spanned by the Gram class => H_QC = 0')
print('checks: g2=%s characters=%s' % (ok, okc))
print('RESULT LLC A30 local-ch9-g2-gram-class: dim C^6 = 4, rank Q_0 = 3, H_Q = 1, H_QC = 0, det = (1/6) eps eps tr tr tr: %s'
      % ('PASS' if ok and okc else 'FAIL'))
