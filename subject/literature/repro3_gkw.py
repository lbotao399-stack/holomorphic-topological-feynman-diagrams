#!/usr/bin/env python3
"""GKW arXiv:2403.13049 rows 12 (Figs. 3-4: square-pentagon almost 3-Laman graph of degree 1 and its quadratic identity)
and 57 ((255), App. C: 12 + 12 graphs cancel pairwise; remaining 12 by the square identity).

Quadratic identity (66): sum_S sigma'(Gamma,S) I_{Gamma[S]}(lambda + d; z) I_{Gamma(S)}(lambda; z) = 0, d_v of (67).
I_Gamma = K_htk (code/htk, D = H + T, T = 0), root of each graph = its last listed vertex; segment: K = e^{-lambda_u.z_e}.
Signs sigma' are not taken from the paper: the relation among the terms is computed as the nullspace of the
term values at random points (and z-orders); the claim holds iff the nullspace is 1-dimensional with entries +-1.
  Gamma[S] a segment e = (u,w): e^{-(lambda_u + d_u).z_e} acts as the shift z_e' -> z_e' -+ z_e on edges e' at u.
  Gamma(S) a segment: d acts on e^{-mu.z_e} as multiplication by -mu.
  Gamma[S] the square of Fig. 3 at z = 0: I_sq(mu;0) = c det(mu_a, mu_b, mu_c) (fitted, checked), d = first and second
  derivatives of I_{Gamma(S)} obtained from htk Taylor coefficients by polarization.
"""
import sys, os, random, itertools, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', '..', 'code')))
from fractions import Fraction as F
from math import factorial
import flint
from htk import Graph, sp_reduce

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)
T0 = time.time()
rng = random.Random(240313049)

_red = {}
def Kser(verts, edges, lam, z, N, D):
    """s-series of K_htk(lam; s z); verts ordered, root = verts[-1]; lam: dict vertex -> D-vector (root ignored)"""
    key = (tuple(verts), tuple(edges), D)
    if key not in _red:
        idx = {v: i for i, v in enumerate(verts)}
        _red[key] = sp_reduce(Graph(len(verts), [(idx[a], idx[b]) for a, b in edges]), D=D)
    zl = [list(z.get(e, [F(0)] * D)) for e in edges]
    return [F(k) for k in _red[key].taylor([list(lam[v]) for v in verts[:-1]], zl, N)]
def vec(D, k=7):
    return [F(rng.randint(-k, k)) for _ in range(D)]
def vsum(*vs):
    return [sum(c) for c in zip(*vs)]
def vneg(a):
    return [-x for x in a]
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))
def expser(c, N):
    return [c ** m / factorial(m) for m in range(N + 1)]
def smul(a, b):
    N = len(a) - 1
    return [sum(a[i] * b[m - i] for i in range(m + 1)) for m in range(N + 1)]
def nullspace(cols_by_sample, ncols):
    A = flint.fmpq_mat(len(cols_by_sample), ncols)
    for i, r in enumerate(cols_by_sample):
        for j, x in enumerate(r):
            A[i, j] = flint.fmpq(x.numerator, x.denominator)
    R, rk = A.rref()
    if ncols - rk != 1:
        return ncols - rk, None
    piv = []
    for i in range(rk):
        for j in range(ncols):
            if R[i, j] != 0:
                piv.append(j); break
    free = [j for j in range(ncols) if j not in piv][0]
    v = [F(0)] * ncols
    v[free] = F(1)
    for i, j in enumerate(piv):
        v[j] = -F(int(R[i, free].p), int(R[i, free].q))
    s = v[0]
    return 1, [x / s for x in v]

# ------------------------------------------------------------------ Laman bookkeeping
def n_laman_ok(V, E, n, almost=False):
    """global: n|V| = (n-1)|E| + n + 1 (>= if almost); local (56) on every induced subgraph with >= 2 vertices"""
    glob = n * len(V) - (n - 1) * len(E) - n - 1
    if (glob != 0 and not almost) or glob < 0:
        return False
    for k in range(2, len(V)):
        for sub in itertools.combinations(V, k):
            ss = set(sub)
            es = [e for e in E if e[0] in ss and e[1] in ss]
            if n * k < (n - 1) * len(es) + n + 1:
                return False
    return True
def connected(V, E):
    V = list(V)
    seen, st = {V[0]}, [V[0]]
    while st:
        a = st.pop()
        for u, w in E:
            for x, y in ((u, w), (w, u)):
                if x == a and y not in seen:
                    seen.add(y); st.append(y)
    return len(seen) == len(V)
def laman_subsets(V, E, n):
    out = []
    for k in range(2, len(V)):
        for sub in itertools.combinations(V, k):
            ss = set(sub)
            es = [e for e in E if e[0] in ss and e[1] in ss]
            if not connected(sub, es) or not n_laman_ok(list(sub), es, n):
                continue
            P = 'P'
            V2 = [v for v in V if v not in ss] + [P]
            E2 = [((P if a in ss else a), (P if b in ss else b)) for a, b in E if not (a in ss and b in ss)]
            if n_laman_ok(V2, E2, n):
                out.append((sub, es, V2, E2))
    return out

# ================================================================== row 12: square-pentagon
print("== row 12: GKW Figs. 3-4, square-pentagon, (H,T) = (3,0)")
V = [1, 2, 3, 4, 5, 6, 7]
E = [(1, 2), (1, 3), (1, 6), (2, 5), (2, 7), (3, 4), (4, 5), (6, 7)]   # square 1-2-7-6, pentagon 1-3-4-5-2, shared edge (1,2)
tau = 3 * len(V) - 2 * len(E) - 4
almost = n_laman_ok(V, E, 3, almost=True)
LS = laman_subsets(V, E, 3)
desc = [(sub, len(es), len(E2)) for sub, es, V2, E2 in LS]
fig3 = any(set(sub) == {1, 2, 6, 7} for sub, *_ in LS)
rec('12', tau == 1 and almost and len(LS) == 5 and fig3)
print("  |V|=7, |E|=8: tau = 3|V| - 2|E| - 4 = %d; local condition (56) on all induced subgraphs: %s" % (tau, almost))
print("  Laman S with Gamma(S) 3-Laman: %s  (4 pentagon-only edges -> two squares sharing an edge; the square {1,2,6,7} of Fig. 3 -> square)"
      % desc)
D = 3
# square Gamma[S] = {1,2,6,7} at z = 0: fit I_sq(mu1, mu2, mu6; root 7) = c det(mu1, mu2, mu6)
SQ_V, SQ_E = [1, 2, 6, 7], [(1, 2), (1, 6), (2, 7), (6, 7)]
def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))
cs = set()
for _ in range(4):
    mu = {v: vec(3) for v in SQ_V}
    k = Kser(SQ_V, SQ_E, mu, {}, 0, 3)[0]
    dd = det3(mu[1], mu[2], mu[6])
    cs.add(k / dd if dd else None)
csq = cs.pop() if len(cs) == 1 else None
print("  I_sq(mu; z=0) / det(mu_1, mu_2, mu_6) = %s (constant over samples: %s)" % (csq, csq is not None))
rec('12', csq is not None)
# Gamma(S) of the square: square P-3-4-5, edges (P,3) <- (1,3), (3,4), (4,5), (P,5) <- (2,5); root P
GS_V, GS_E = [3, 4, 5, 'P'], [('P', 3), (3, 4), (4, 5), ('P', 5)]
def square_term(lam):
    """c [det(mu1, mu2, lam6) with mu1 = lam1 + d_{z13}, mu2 = lam2 + d_{z25}] applied to I_{Gamma(S)}(lam; z) at z = 0"""
    lamS = dict(lam); lamS['P'] = vsum(lam[1], lam[2], lam[6], lam[7])
    def K(zd, order):
        return Kser(GS_V, GS_E, lamS, zd, order, 3)[order]
    F0 = K({}, 0)
    e13, e25 = ('P', 3), ('P', 5)
    unit = lambda a: [F(1) if i == a else F(0) for i in range(3)]
    d13 = [K({e13: unit(a)}, 1) for a in range(3)]
    d25 = [K({e25: unit(a)}, 1) for a in range(3)]
    d2 = [[K({e13: unit(a), e25: unit(b)}, 2) - K({e13: unit(a)}, 2) - K({e25: unit(b)}, 2) for b in range(3)] for a in range(3)]
    tot = F(0)
    l1, l2, l6 = lam[1], lam[2], lam[6]
    for a, b, c in itertools.permutations(range(3)):
        sg = 1 if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
        tot += sg * l6[c] * (l1[a] * l2[b] * F0 + l1[a] * d25[b] + d13[a] * l2[b] + d2[a][b])
    return csq * tot
def seg_term_z0(lam, e):
    """Gamma[S] = segment e: at z = 0 the term is I_{Gamma(S)}(lam; 0)"""
    u, w = e
    V2 = [v for v in V if v not in (u, w)] + ['P']
    E2 = [(('P' if a in (u, w) else a), ('P' if b in (u, w) else b)) for a, b in E if (a, b) != e]
    lamS = dict(lam); lamS['P'] = vsum(lam[u], lam[w])
    return Kser(V2, E2, lamS, {}, 0, 3)[0]
seg_edges = [tuple(es[0]) for sub, es, V2, E2 in LS if len(sub) == 2]
rows = []
for _ in range(10):
    lam = {v: vec(3, 5) for v in V[:-1]}
    lam[7] = vneg(vsum(*[lam[v] for v in V[:-1]]))
    rows.append([seg_term_z0(lam, e) for e in seg_edges] + [square_term(lam)])
kd, nv = nullspace(rows, len(rows[0]))
rec('12', kd == 1 and nv is not None and all(abs(x) == 1 for x in nv))
print("  (66) at z = 0, terms [segment %s ; square {1,2,6,7}]: relation space dim %d, relation %s  (%.1f s)"
      % (seg_edges, kd, [str(x) for x in nv] if nv else None, time.time() - T0))

# ================================================================== row 57: (255), App. C
print("== row 57: GKW (255): graphs of the 4-argument associativity relation, H = 2")
ops = [1, 2, 3, 4]
def canon(E):
    return frozenset(frozenset(e) for e in E)
def kind(E):
    deg = {v: sum(v in e for e in E) for v in ops}
    if sorted(deg.values()) == [2, 2, 2, 2]:
        return 'square'
    if sorted(deg.values()) == [1, 2, 2, 3]:
        return 'paw'
    return 'other'
seg_inner, tri_inner = [], []
for i, j in itertools.combinations(ops, 2):          # {{O_i, O_j}, O_k, O_l}: 6 terms
    k, l = [v for v in ops if v not in (i, j)]
    for x in (i, j):
        for y in (i, j):
            seg_inner.append(((i, j), canon([(i, j), (x, k), (y, l), (k, l)])))
for trip in itertools.combinations(ops, 3):          # {{O_i, O_j, O_k}, O_l}: 4 terms
    l = [v for v in ops if v not in trip][0]
    i, j, k = trip
    for x in trip:
        tri_inner.append((trip, canon([(i, j), (i, k), (j, k), (x, l)])))
from collections import Counter
cs_ = Counter(('seg', kind([tuple(e) for e in g])) for _, g in seg_inner)
ct_ = Counter(('tri', kind([tuple(e) for e in g])) for _, g in tri_inner)
paw_seg = [g for _, g in seg_inner if kind([tuple(e) for e in g]) == 'paw']
paw_tri = [g for _, g in tri_inner if kind([tuple(e) for e in g]) == 'paw']
sq_seg = Counter(g for _, g in seg_inner if kind([tuple(e) for e in g]) == 'square')
bij = sorted(paw_seg, key=str) == sorted(paw_tri, key=str) and len(set(paw_seg)) == 12
rec('57', cs_[('seg', 'paw')] == 12 and cs_[('seg', 'square')] == 12 and ct_[('tri', 'paw')] == 12 and bij
    and len(sq_seg) == 3 and set(sq_seg.values()) == {4})
print("  6 x 4 = %d graphs with inner 2-bracket: %d paw (triangle + pendant), %d 4-cycle; 4 x 3 = %d graphs with inner 3-bracket: %d paw"
      % (len(seg_inner), cs_[('seg', 'paw')], cs_[('seg', 'square')], len(tri_inner), ct_[('tri', 'paw')]))
print("  the 12 labelled paws occur once in each family (bijection): %s; the 12 4-cycle graphs = 3 labelled squares x 4 inner edges: %s"
      % (bij, dict(Counter(sq_seg.values()))))
# quadratic identities with htk (H = 2), z-series to order NZ
NZ = 3
def term_seg_inner(Vg, Eg, lam, z, e):
    """Gamma[S] = segment e = (u,w) (root w): e^{-lam_u.z_e} I_{Gamma(S)}(lam; z shifted); Gamma(S) root = 'P'"""
    u, w = e
    V2 = [v for v in Vg if v not in (u, w)] + ['P']
    E2, z2 = [], {}
    for (a, b) in Eg:
        if (a, b) == e:
            continue
        a2, b2 = ('P' if a in (u, w) else a), ('P' if b in (u, w) else b)
        zz = list(z[(a, b)])
        if a == u and b not in (u, w):
            zz = [p - q for p, q in zip(zz, z[e])]
        if b == u and a not in (u, w):
            zz = [p + q for p, q in zip(zz, z[e])]
        E2.append((a2, b2)); z2[(a2, b2)] = zz
    lamS = dict(lam); lamS['P'] = vsum(lam[u], lam[w])
    I2 = Kser(V2, E2, lamS, z2, NZ, 2)
    return smul(expser(-dot(lam[u], z[e]), NZ), I2)
def term_seg_outer(Vg, Eg, lam, z, S, e):
    """Gamma(S) = segment along e (one end c in S, other p outside); Gamma[S] on S with lam_c + d_c, d acting on e^{-mu.z_e}"""
    a, b = e
    c, p = (a, b) if a in S else (b, a)
    lamP = vsum(*[lam[v] for v in S])
    if (a, b) == (c, p):      # P -> p, root p: e^{-lam_P.z_e}; d_c = +d_{z_e} -> -lam_P
        mu, shift = lamP, vneg(lamP)
    else:                      # p -> P, root P: e^{-lam_p.z_e}; d_c = -d_{z_e} -> +lam_p
        mu, shift = lam[p], lam[p]
    lam2 = dict(lam); lam2[c] = vsum(lam[c], shift)
    Ein = [x for x in Eg if x[0] in S and x[1] in S]
    Vin = list(S)
    Iin = Kser(Vin, Ein, lam2, {x: z[x] for x in Ein}, NZ, 2)
    return smul(expser(-dot(mu, z[e]), NZ), Iin)
def paw_check(center, pend, k, l, orient):
    Vg = [center, pend, k, l]
    Eg = [orient((center, pend)), orient((center, k)), orient((center, l)), orient((k, l))]
    rows = []
    for _ in range(3):
        lam = {v: vec(2) for v in Vg}
        lam[l] = vneg(vsum(lam[center], lam[pend], lam[k]))
        z = {x: vec(2) for x in Eg}
        Vg_r = [pend, k, l, center]                     # root order irrelevant for Gamma[S], Gamma(S) built separately
        t1 = term_seg_inner(Vg_r, Eg, lam, z, orient((center, pend)))
        t2 = term_seg_outer(Vg_r, Eg, lam, z, [k, l, center], orient((center, pend)))
        rows += [[x, y] for x, y in zip(t1, t2)]
    return nullspace(rows, 2)
def square_check(cyc, orient):
    Eg = [orient((cyc[i], cyc[(i + 1) % 4])) for i in range(4)]
    rows = []
    for _ in range(3):
        lam = {v: vec(2) for v in cyc}
        lam[cyc[3]] = vneg(vsum(lam[cyc[0]], lam[cyc[1]], lam[cyc[2]]))
        z = {x: vec(2) for x in Eg}
        ts = [term_seg_inner(list(cyc), Eg, lam, z, e) for e in Eg]
        rows += [list(r) for r in zip(*ts)]
    return nullspace(rows, 4)
up = lambda e: (min(e), max(e))
res_paw = []
for c in ops:
    for p in ops:
        if p == c:
            continue
        k, l = [v for v in ops if v not in (c, p)]
        res_paw.append(paw_check(c, p, k, l, up))
res_sq = [square_check(cyc, up) for cyc in ([1, 2, 3, 4], [1, 2, 4, 3], [1, 3, 2, 4])]
ok_paw = all(kd == 1 and nv is not None and all(abs(x) == 1 for x in nv) for kd, nv in res_paw)
ok_sq = all(kd == 1 and nv is not None and all(abs(x) == 1 for x in nv) for kd, nv in res_sq)
rec('57', ok_paw and ok_sq)
print("  paw identity (66) [S = pendant edge, S = triangle], 12 labelled paws, edges oriented low -> high, z-series to O(z^%d): "
      "relation dim 1 with coefficients +-1: %s; relations %s" % (NZ, ok_paw, sorted({str([str(x) for x in nv]) for kd, nv in res_paw if nv})))
print("  square identity (66) [4 edge contractions], 3 labelled squares: relation dim 1 with coefficients +-1: %s; relations %s  (%.1f s)"
      % (ok_sq, sorted({str([str(x) for x in nv]) for kd, nv in res_sq if nv}), time.time() - T0))

rows_ = ['12', '57']
print("checks: Laman enumeration (55)-(57), htk K series (D = 2, 3), exact nullspaces of term values")
print("rows PASS:", [r for r in rows_ if OK.get(r)], "; FAIL:", [r for r in rows_ if not OK.get(r)])
print("RESULT GKW Figs. 3-4, (255): replay %s" % ("PASS" if all(OK.get(r) for r in rows_) else "FAIL"))
