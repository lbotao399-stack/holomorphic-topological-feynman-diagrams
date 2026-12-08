#!/usr/bin/env python3
"""Exact direct computation of n_4 = Tr_{g(x)g}(P Omega^4), Omega = sum_b ad(e_b)(x)ad(e^b),
dual basis w.r.t. the Killing form, from explicit structure constants.

Constructions
  sl_N, so_N, sp_N : explicit matrix bases (so/sp w.r.t. an antidiagonal form), structure
                     constants by exact coordinates of commutators.
  E6, E7, E8, D4, A_n, D_n : Chevalley-type basis with the Frenkel--Kac sign cocycle.
  G2, F4 (and B3, C3 as cross-checks) : fixed points of a diagram automorphism of D4, E6
                     (D4, A5) acting by e_alpha -> e_{sigma alpha} (sigma-invariant cocycle).
Checks per algebra
  antisymmetry; Jacobi (all basis triples if dim<=60, else random large-integer triples);
  Omega computed exactly on all of g(x)g; it is block diagonal in total Cartan weight (asserted
  column by column), blocks handled with python-flint exact matrices;
  dense d^2 x d^2 recomputation without blocks for dim<=DENSE_MAX (env, default 36);
  Tr Omega^k, Tr P Omega^k (k=0..4); spectral identities on Lambda^2 and S^2;
  multiplicities of the S^2 eigenvalues from traces vs Landsberg--Manivel dimensions;
  n_4 vs  dim[(3t p2 - p3)/(16 t^3) - 1/8]  and 8 n_4 - 3 dim vs tab:vogel.
Usage: verify_n4.py NAME [NAME ...]   names: slN soN spN G2 F4 E6 E7 E8 B3fold C3fold
"""
import sys
import time
import json
import random
from fractions import Fraction as Fr
from itertools import combinations

import flint

T0 = time.time()


def log(*a):
    print(f'[{time.time()-T0:8.1f}s]', *a, flush=True)


def clean(q):
    q = Fr(q)
    return int(q) if q.denominator == 1 else q


# ---------------------------------------------------------------- algebra container
class Alg:
    """basis 0..d-1; br[a][x] = {c: coeff} for [e_a, e_x]; cartan = list of indices."""

    def __init__(self, name, d, br, cartan):
        self.name, self.d, self.br, self.cartan = name, d, br, cartan


def bracket_vec(alg, u, v):
    out = {}
    for a, ua in u.items():
        row = alg.br[a]
        for x, vx in v.items():
            r = row.get(x)
            if r:
                for c, k in r.items():
                    out[c] = out.get(c, 0) + ua*vx*k
    return {c: k for c, k in out.items() if k != 0}


def check_lie(alg, rng):
    d = alg.d
    for a in range(d):
        for x in range(d):
            u = alg.br[a].get(x, {})
            w = alg.br[x].get(a, {})
            assert set(u) == set(w) and all(u[c] == -w[c] for c in u), ('antisym', a, x)
    if d <= 60:
        trip = [({i: 1}, {j: 1}, {k: 1}) for i in range(d) for j in range(d) for k in range(d) if i < j < k]
        kind = f'all {len(trip)} basis triples'
    else:
        trip = [tuple({i: rng.randint(-10**12, 10**12) for i in range(d)} for _ in range(3)) for _ in range(3)]
        kind = '3 random triples, coefficients in [-1e12,1e12]'
    for x, y, z in trip:
        s = {}
        for (p, q, r) in ((x, y, z), (y, z, x), (z, x, y)):
            for c, k in bracket_vec(alg, p, bracket_vec(alg, q, r)).items():
                s[c] = s.get(c, 0) + k
        assert all(k == 0 for k in s.values()), 'Jacobi'
    return kind


def weights(alg):
    wt = []
    for x in range(alg.d):
        w = []
        for h in alg.cartan:
            r = alg.br[h].get(x, {})
            assert set(r) <= {x}, ('not a weight vector', x)
            w.append(clean(r.get(x, 0)))
        wt.append(tuple(w))
    return wt


def inv_fr(M):
    n = len(M)
    A = [[Fr(v) for v in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [v/p for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [vr - f*vc for vr, vc in zip(A[r], A[col])]
    return [row[n:] for row in A]


def killing_inverse(alg, wt):
    """Glist = [(a, b, G^{ab})] with G = K^{-1}, K_ab = Tr(ad a ad b)."""
    groups = {}
    for x, w in enumerate(wt):
        groups.setdefault(w, []).append(x)

    def K(a, b):
        s = 0
        for x, r in alg.br[b].items():
            for c, k in r.items():
                s += k*alg.br[a].get(c, {}).get(x, 0)
        return s
    G = []
    for w, I in groups.items():
        J = groups[tuple(-v for v in w)]
        Kb = [[K(a, b) for b in J] for a in I]
        Gb = inv_fr(Kb)               # G[J,I] = (K[I,J])^{-1}
        for jj, b in enumerate(J):
            for ii, a in enumerate(I):
                if Gb[jj][ii] != 0:
                    G.append((b, a, Gb[jj][ii]))
    return G, groups


def lcm(a, b):
    from math import gcd
    return a*b//gcd(a, b)


# ---------------------------------------------------------------- core computation
def omega_traces(alg, vogel, dense_max=int(__import__('os').environ.get('DENSE_MAX', 36))):
    d = alg.d
    wt = weights(alg)
    Glist, groups = killing_inverse(alg, wt)
    D = 1
    for _, _, g in Glist:
        D = lcm(D, Fr(g).denominator)
    for a in range(d):
        for r in alg.br[a].values():
            for k in r.values():
                D = lcm(D, Fr(k).denominator)  # never triggered for integral structure constants
    Gint = [(a, b, int(g*D)) for a, b, g in Glist]
    # all coefficients integral?
    integral = all(Fr(k).denominator == 1 for a in range(d) for r in alg.br[a].values() for k in r.values())
    # blocks by total weight
    blocks = {}
    for x in range(d):
        for y in range(d):
            blocks.setdefault(tuple(u+v for u, v in zip(wt[x], wt[y])), []).append((x, y))
    sizes = sorted((len(v) for v in blocks.values()), reverse=True)
    log(f'{alg.name}: dim {d}, rank {len(alg.cartan)}, Killing-inverse denominator D={D}, '
        f'{len(blocks)} weight blocks, largest {sizes[:3]}, integral={integral}')
    t, v = vogel
    trO = [Fr(0)]*5
    trPO = [Fr(0)]*5
    # S^2 annihilator: (W+1) prod_{distinct x}(W + x/(2t)), W = Omega_K = B/D
    roots = sorted(set([Fr(-1)] + [Fr(-x)/(2*t) for x in v]))
    # polynomial coefficients in B: prod (B - r D)
    poly = [Fr(1)]
    for r in roots:
        poly = [Fr(0)] + poly
        for i in range(len(poly)-1):
            poly[i] += -r*D*poly[i+1]
    spec_ok_L = spec_ok_S = True
    for key, pairs in blocks.items():
        n = len(pairs)
        idx = {p: i for i, p in enumerate(pairs)}
        perm = [idx[(y, x)] for (x, y) in pairs]
        M = flint.fmpz_mat(n, n) if integral else flint.fmpq_mat(n, n)
        for j, (x, y) in enumerate(pairs):
            col = {}
            bx = [alg.br[a].get(x) for a in range(d)]
            by = [alg.br[b].get(y) for b in range(d)]
            for a, b, g in Gint:
                u = bx[a]
                if not u:
                    continue
                w = by[b]
                if not w:
                    continue
                for c, ku in u.items():
                    for e, kw in w.items():
                        col[(c, e)] = col.get((c, e), 0) + g*ku*kw
            for p, val in col.items():
                if val != 0:
                    i = idx[p]          # KeyError would mean Omega leaves the weight block
                    M[i, j] = val if integral else flint.fmpq(Fr(val).numerator, Fr(val).denominator)
        P = [M]
        P.append(M*M)
        P.append(P[1]*M)
        P.append(P[1]*P[1])
        trO[0] += n
        trPO[0] += sum(1 for i in range(n) if perm[i] == i)
        for k in range(1, 5):
            Mk = P[k-1]
            trO[k] += sum(Fr(int(Mk[i, i])) if integral else Fr(str(Mk[i, i])) for i in range(n))
            trPO[k] += sum(Fr(int(Mk[perm[i], i])) if integral else Fr(str(Mk[perm[i], i])) for i in range(n))
        # Lambda^2: W(W+1/2)(1-P)=0  <=>  X = 2 B^2 + D B satisfies X[:,j] = X[:,perm j]
        X = 2*P[1] + D*P[0]
        for i in range(n):
            for j in range(n):
                if X[i, j] != X[i, perm[j]]:
                    spec_ok_L = False
        # S^2: Q = poly(B), Q (1+P) = 0
        Q = flint.fmpq_mat(n, n)
        for k, ck in enumerate(poly):
            if ck == 0:
                continue
            Bk = flint.fmpq_mat(n, n, [int(i == j) for i in range(n) for j in range(n)]) if k == 0 else flint.fmpq_mat(P[k-1])
            Q = Q + Bk*flint.fmpq(ck.numerator, ck.denominator)
        for i in range(n):
            for j in range(n):
                if Q[i, j] != -Q[i, perm[j]]:
                    spec_ok_S = False
    trO = [x/D**k for k, x in enumerate(trO)]
    trPO = [x/D**k for k, x in enumerate(trPO)]
    res = dict(D=D, trO=trO, trPO=trPO, spec_L=spec_ok_L, spec_S=spec_ok_S, roots=roots)
    if d <= dense_max:
        res['dense_n4'] = dense_n4(alg, Gint, D, integral)
    return res


def dense_n4(alg, Gint, D, integral):
    """No weight blocks: full d^2 x d^2 matrix M = D*Omega_K, then
    Tr(P M^4) = sum_{i,j} (M^2)_{P i, j} (M^2)_{j, i}, divided by D^4."""
    d = alg.d
    n = d*d
    acc = {}
    for x in range(d):
        for y in range(d):
            j = x*d + y
            for a, b, g in Gint:
                u = alg.br[a].get(x)
                w = alg.br[b].get(y)
                if u and w:
                    for c, ku in u.items():
                        for e, kw in w.items():
                            acc[(c*d+e, j)] = acc.get((c*d+e, j), 0) + g*ku*kw
    if integral:
        M = flint.fmpz_mat(n, n)
        for (i, j), v in acc.items():
            if v:
                M[i, j] = int(v)
    else:
        M = flint.fmpq_mat(n, n)
        for (i, j), v in acc.items():
            if v:
                M[i, j] = flint.fmpq(Fr(v).numerator, Fr(v).denominator)
    del acc
    M2 = M*M
    del M
    conv = (lambda z: int(z)) if integral else (lambda z: Fr(str(z)))
    s = 0
    for i in range(n):
        pi = (i % d)*d + i//d
        for j in range(n):
            a = M2[pi, j]
            if a != 0:
                s += conv(a)*conv(M2[j, i])
    return Fr(s)/D**4


# ---------------------------------------------------------------- matrix constructions
def matrix_algebra(name, mats, N):
    """mats: list of dict {(i,j): int}. Coordinates via an invertible pivot submatrix."""
    import sympy as sp
    d = len(mats)
    pos = sorted({p for m in mats for p in m})
    B = sp.Matrix(d, len(pos), lambda r, c: mats[r].get(pos[c], 0))
    _, piv = B.rref()
    assert len(piv) == d
    S = [pos[c] for c in piv]
    BS = sp.Matrix(d, d, lambda r, c: mats[r].get(S[c], 0))
    BSi = BS.inv()
    BSi = [[Fr(int(sp.fraction(BSi[i, j])[0]), int(sp.fraction(BSi[i, j])[1])) for j in range(d)] for i in range(d)]

    def mul(A, Bm):
        out = {}
        for (i, k), va in A.items():
            for (k2, j), vb in Bm.items():
                if k == k2:
                    out[(i, j)] = out.get((i, j), 0) + va*vb
        return out

    def coords(Mx):
        row = [Mx.get(p, 0) for p in S]
        c = [sum(row[i]*BSi[i][j] for i in range(d) if row[i]) for j in range(d)]
        rec = {}
        for j, cj in enumerate(c):
            if cj:
                for p, v in mats[j].items():
                    rec[p] = rec.get(p, 0) + cj*v
        rec = {p: v for p, v in rec.items() if v != 0}
        Mc = {p: v for p, v in Mx.items() if v != 0}
        assert rec == Mc, 'not closed'
        return {j: clean(cj) for j, cj in enumerate(c) if cj}
    br = [dict() for _ in range(d)]
    for a in range(d):
        for b in range(d):
            A, Bm = mats[a], mats[b]
            com = mul(A, Bm)
            for p, v in mul(Bm, A).items():
                com[p] = com.get(p, 0) - v
            co = coords(com)
            if co:
                br[a][b] = co
    cartan = [a for a, m in enumerate(mats) if all(i == j for (i, j) in m)]
    return Alg(name, d, br, cartan)


def sl(N):
    mats = [{(i, j): 1} for i in range(N) for j in range(N) if i != j]
    mats += [{(i, i): 1, (i+1, i+1): -1} for i in range(N-1)]
    return matrix_algebra(f'sl{N}', mats, N)


def so(N):
    # X = J (E_ij - E_ji), J_{i,N-1-i} = 1:  X = E_{i' j} - E_{j' i}
    mats = []
    for i in range(N):
        for j in range(i+1, N):
            m = {}
            m[(N-1-i, j)] = m.get((N-1-i, j), 0) + 1
            m[(N-1-j, i)] = m.get((N-1-j, i), 0) - 1
            mats.append({p: v for p, v in m.items() if v})
    return matrix_algebra(f'so{N}', mats, N)


def sp_(N):
    # X = J S, S symmetric, J_{i,N-1-i} = 1 (i<n), -1 (i>=n)
    n = N//2
    Jrow = {i: (N-1-i, 1 if i < n else -1) for i in range(N)}
    mats = []
    for i in range(N):
        for j in range(i, N):
            S = {(i, j): 1, (j, i): 1} if i != j else {(i, i): 1}
            m = {}
            for (k, l), v in S.items():
                # (J S)_{r l} = J_{r k} S_{k l}; J_{r k} nonzero iff k = N-1-r
                r = N-1-k
                m[(r, l)] = m.get((r, l), 0) + Jrow[r][1]*v
            mats.append({p: v for p, v in m.items() if v})
    return matrix_algebra(f'sp{N}', mats, N)


# ---------------------------------------------------------------- Frenkel--Kac and folding
def cartan_matrix(kind, r):
    A = [[2*int(i == j) for j in range(r)] for i in range(r)]
    edges = []
    if kind == 'A':
        edges = [(i, i+1) for i in range(r-1)]
    elif kind == 'D':
        edges = [(i, i+1) for i in range(r-2)] + [(r-3, r-1)]
    elif kind == 'E':   # Bourbaki 1-3-4-5-..., 2-4  (0-based: 0-2, 2-3, 3-4, ..., 1-3)
        edges = [(0, 2), (2, 3), (1, 3)] + [(i, i+1) for i in range(3, r-1)]
    for i, j in edges:
        A[i][j] = A[j][i] = -1
    return A, edges


def roots_of(A):
    r = len(A)
    simple = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    seen = set(simple)
    todo = list(simple)
    while todo:
        b = todo.pop()
        for i in range(r):
            p = sum(b[j]*A[j][i] for j in range(r))
            nb = tuple(b[j] - p*int(j == i) for j in range(r))
            if nb not in seen:
                seen.add(nb)
                todo.append(nb)
    return sorted(seen)


def fk_algebra(name, kind, r, orient):
    """orient: set of directed edges (i,j) with eps_ij = -1; eps_ii = -1."""
    A, edges = cartan_matrix(kind, r)
    for i, j in edges:
        assert ((i, j) in orient) != ((j, i) in orient)
    R = roots_of(A)
    neg1 = [[(i == j) or ((i, j) in orient) for j in range(r)] for i in range(r)]

    def eps(al, be):
        s = sum(al[i]*be[j] for i in range(r) for j in range(r) if neg1[i][j])
        return -1 if s % 2 else 1

    def ip(al, be):
        return sum(al[i]*A[i][j]*be[j] for i in range(r) for j in range(r))
    idx = {al: k for k, al in enumerate(R)}
    d = len(R) + r
    H = list(range(len(R), d))
    br = [dict() for _ in range(d)]
    for al in R:
        a = idx[al]
        for be in R:
            s = tuple(x+y for x, y in zip(al, be))
            if s in idx:
                br[a][idx[be]] = {idx[s]: eps(al, be)}
            elif all(v == 0 for v in s):
                br[a][idx[be]] = {H[i]: eps(al, be)*al[i] for i in range(r) if al[i]}
        for i in range(r):
            hi = tuple(int(j == i) for j in range(r))
            k = ip(hi, al)
            if k:
                br[H[i]][a] = {a: k}
                br[a][H[i]] = {a: -k}
    alg = Alg(name, d, br, H)
    alg.roots, alg.idx, alg.r = R, idx, r
    return alg


def fold(big, sigma, name):
    """sigma: permutation of simple-root indices; tau(e_al) = e_{sigma al}, tau(h_i) = h_{sigma i}."""
    r = big.r

    def sig_root(al):
        out = [0]*r
        for i in range(r):
            out[sigma[i]] = al[i]
        return tuple(out)
    tau = [None]*big.d
    for al, k in big.idx.items():
        tau[k] = big.idx[sig_root(al)]
    for i in range(r):
        tau[big.cartan[i]] = big.cartan[sigma[i]]
    # tau is an automorphism
    for a in range(big.d):
        for x, rr in big.br[a].items():
            img = {tau[c]: k for c, k in rr.items()}
            assert big.br[tau[a]].get(tau[x], {}) == img, 'tau not automorphism'
    orbits, seen = [], set()
    for a in range(big.d):
        if a in seen:
            continue
        o, b = [], a
        while b not in o:
            o.append(b)
            b = tau[b]
        seen.update(o)
        orbits.append(o)
    rep = {o[0]: k for k, o in enumerate(orbits)}
    orb_of = {}
    for k, o in enumerate(orbits):
        for b in o:
            orb_of[b] = k
    d = len(orbits)
    br = [dict() for _ in range(d)]
    for k1, o1 in enumerate(orbits):
        for k2, o2 in enumerate(orbits):
            s = bracket_vec(big, {a: 1 for a in o1}, {b: 1 for b in o2})
            if not s:
                continue
            out = {}
            for c, v in s.items():
                kk = orb_of[c]
                assert all(s.get(cc, 0) == v for cc in orbits[kk])
                out[kk] = v
            br[k1][k2] = out
    cartan = sorted({orb_of[h] for h in big.cartan})
    return Alg(name, d, br, cartan)


# ---------------------------------------------------------------- Vogel data and paper table
def vogel_params(name):
    if name.startswith(('sl', 'so', 'sp')):
        N = int(name[2:])
        return {'sl': (-2, 2, N), 'so': (-2, 4, N-4), 'sp': (-2, 1, Fr(N+4, 2))}[name[:2]], name[:2], N
    return {'G2': (-2, Fr(10, 3), Fr(8, 3)), 'F4': (-2, 5, 6), 'E6': (-2, 6, 8), 'E7': (-2, 8, 12),
            'E8': (-2, 12, 20), 'B3fold': (-2, 4, 3), 'C3fold': (-2, 1, 5), 'D4fk': (-2, 4, 4)}[name], name, None


def table_entry(fam, N):
    if fam == 'sl':
        return Fr(-3*(N*N-1)*(N*N-4), N*N)
    if fam == 'so':
        return Fr(-3*N*(N-1)*(N-3)*(N-4)*(N+2), 2*(N-2)**3)
    if fam == 'sp':
        return Fr(-3*N*(N-2)*(N+1)*(N+3)*(N+4), 2*(N+2)**3)
    return {'G2': Fr(-385, 12), 'F4': Fr(-12740, 81), 'E6': Fr(-975, 4), 'E7': Fr(-34580, 81),
            'E8': Fr(-12152, 15), 'B3fold': table_entry('so', 7), 'C3fold': table_entry('sp', 6),
            'D4fk': table_entry('so', 8)}[fam]


def build(name):
    if name.startswith('sl'):
        return sl(int(name[2:]))
    if name.startswith('so'):
        return so(int(name[2:]))
    if name.startswith('sp'):
        return sp_(int(name[2:]))
    if name == 'D4fk':
        return fk_algebra('D4fk', 'D', 4, {(1, 0), (1, 2), (1, 3)})
    if name == 'G2':
        return fold(fk_algebra('D4', 'D', 4, {(1, 0), (1, 2), (1, 3)}), [2, 1, 3, 0], 'G2')
    if name == 'B3fold':   # D4 with nodes 2,3 swapped
        return fold(fk_algebra('D4', 'D', 4, {(1, 0), (1, 2), (1, 3)}), [0, 1, 3, 2], 'B3fold')
    if name == 'C3fold':   # A5 chain 0-1-2-3-4, orientation away from node 2
        return fold(fk_algebra('A5', 'A', 5, {(1, 0), (2, 1), (2, 3), (3, 4)}), [4, 3, 2, 1, 0], 'C3fold')
    if name == 'F4':       # E6: 0-2-3-4-5, 1-3; sigma: 0<->5, 2<->4
        return fold(fk_algebra('E6', 'E', 6, {(2, 0), (3, 2), (3, 4), (4, 5), (3, 1)}), [5, 1, 4, 3, 2, 0], 'F4')
    if name in ('E6', 'E7', 'E8'):
        r = int(name[1])
        orient = {(0, 2), (2, 3), (1, 3)} | {(i, i+1) for i in range(3, r-1)}
        return fk_algebra(name, 'E', r, orient)
    raise ValueError(name)


def run(name, rng):
    t0 = time.time()
    alg = build(name)
    log(f'{name}: built, dim {alg.d}')
    kind = check_lie(alg, rng)
    log(f'{name}: antisymmetry + Jacobi OK ({kind})')
    v, fam, N = vogel_params(name)
    v = tuple(Fr(x) for x in v)
    t = sum(v)
    d = alg.d
    dimV = (v[0]-2*t)*(v[1]-2*t)*(v[2]-2*t)/(v[0]*v[1]*v[2])
    assert dimV == d, ('dim formula', dimV, d)
    res = omega_traces(alg, (t, v))
    trO, trPO = res['trO'], res['trPO']
    n4 = trPO[4]
    # derived low traces (Killing normalization)
    low = {'TrO1': (trO[1], 0), 'TrPO1': (trPO[1], d), 'TrO2': (trO[2], d), 'TrPO2': (trPO[2], Fr(d, 2)),
           'TrO3': (trO[3], Fr(-d, 4)), 'TrPO3': (trPO[3], 0)}
    low_ok = all(a == b for a, b in low.values())
    p2 = sum(x*x for x in v)
    p3 = sum(x**3 for x in v)
    n4f = d*((3*t*p2 - p3)/(16*t**3) - Fr(1, 8))
    fac = -3*d*(t+v[0])*(t+v[1])*(t+v[2])/(2*t**3)
    tab = table_entry(fam, N)
    # S^2 multiplicities from traces
    roots = res['roots']
    trS = [(trO[k]+trPO[k])/2 for k in range(5)]
    m = len(roots)
    V = [[r**k for r in roots] for k in range(m)]
    Vi = inv_fr(V)   # V[k][j] = roots[j]^k ; solve V mult = trS[:m]
    mult = [sum(Vi[j][k]*trS[k] for k in range(m)) for j in range(m)]
    mult_check = all(sum(mult[j]*roots[j]**k for j in range(m)) == trS[k] for k in range(5))
    multd = {str(-r*2*t): clean(mm) for r, mm in zip(roots, mult)}
    lm = {}
    for i in range(3):
        a, b, c = v[i], v[(i+1) % 3], v[(i+2) % 3]
        if a != b and a != c:
            lm[str(a)] = clean(-t*(b-2*t)*(c-2*t)*(b+t)*(c+t)*(3*a-2*t)/(a**2*(a-b)*b*(a-c)*c))
    out = dict(name=name, dim=d, vogel=[str(x) for x in v], t=str(t),
               traces_O=[str(x) for x in trO], traces_PO=[str(x) for x in trPO],
               low_traces_match_derived=low_ok, spectrum_Lambda2=res['spec_L'], spectrum_S2=res['spec_S'],
               S2_eigen_multiplicities_by_x=multd, LM_dims_Y2=lm, mult_power_sums_k0to4_consistent=mult_check,
               n4_direct=str(n4), n4_formula=str(n4f), match=(n4 == n4f),
               eight_n4_minus_3dim=str(8*n4-3*d), factorized=str(fac), table=str(tab),
               table_match=(8*n4-3*d == tab == fac), seconds=round(time.time()-t0, 1))
    if 'dense_n4' in res:
        out['n4_dense_no_blocks'] = str(res['dense_n4'])
        out['dense_match'] = res['dense_n4'] == n4
    log(json.dumps(out))
    assert out['match'] and out['table_match'] and low_ok and res['spec_L'] and res['spec_S'] and mult_check
    assert out.get('dense_match', True)
    for k, val in lm.items():
        assert multd.get(k, 0) == val, ('LM', k, val, multd)
    return out


if __name__ == '__main__':
    rng = random.Random(20261208)
    allres = []
    for nm in sys.argv[1:]:
        allres.append(run(nm, rng))
    print('SUMMARY')
    for o in allres:
        print(f"{o['name']:8s} dim={o['dim']:4d} n4_direct={o['n4_direct']:>14s} n4_formula={o['n4_formula']:>14s} "
              f"8n4-3dim={o['eight_n4_minus_3dim']:>14s} table={o['table']:>14s} match={o['match'] and o['table_match']} "
              f"{o['seconds']}s")
    print('ALL OK')
