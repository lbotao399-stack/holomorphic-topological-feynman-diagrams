"""bvlib: heat-kernel graph forms, Hepp faces and the graph-level quadratic identity.

Conventions = code/htk/CONVENTIONS.md: root = last vertex; B_ev = delta_{v,e(0)} - delta_{v,e(1)};
positive cycle basis C (det(B^T;C) > 0, htk Graph.cycle_matrix()); RP^{N-1}_{>0} oriented by
iota_E prod_e dt_e (edge order); factor order rho^T, then i = 1..H (outer), r = 1..n (inner).

    Omega_G = U^{-H-T/2} Pf(A)^T ^ prod_{i,r} psi^i_r = U^{-T/2} W_G,   W_G rational in t.

Forms are dicts {bitmask of edges: coefficient in a sympy polys domain K} (K = QQ or QQ(x)).
"""
import functools
import itertools
import random
from fractions import Fraction as Fr

import sympy as sp
from sympy.polys.domains import QQ

import htk
from htk import Graph

# ----------------------------------------------------------------------------- exterior algebra


def sign_merge(a, b):
    """dt_a ^ dt_b = sign * dt_{a|b} (index sets as bitmasks, each in increasing order)."""
    s = 0
    while b:
        low = b & -b
        s += bin(a >> low.bit_length()).count("1")
        b ^= low
    return -1 if s & 1 else 1


def wedge(f, g, K):
    out = {}
    for ma, ca in f.items():
        for mb, cb in g.items():
            if ma & mb:
                continue
            c = ca * cb
            if sign_merge(ma, mb) < 0:
                c = -c
            m = ma | mb
            out[m] = out[m] + c if m in out else c
    return {m: c for m, c in out.items() if not K.is_zero(c)}


def scale(f, c, K):
    return {m: v * c for m, v in f.items() if not K.is_zero(v * c)}


def add(f, g, K):
    out = dict(f)
    for m, v in g.items():
        out[m] = out[m] + v if m in out else v
    return {m: v for m, v in out.items() if not K.is_zero(v)}


def one_form(coeffs, K):
    return {1 << e: c for e, c in enumerate(coeffs) if not K.is_zero(c)}


def kc(K, x):
    """Fraction / int / sympy Rational -> element of K."""
    x = Fr(x) if not isinstance(x, Fr) else x
    return K.convert(QQ(x.numerator, x.denominator))


# ----------------------------------------------------------------------------- linear algebra over K


def solve(A, Bc, K):
    """A X = Bc (A square, Bc list of rows with k columns); Gaussian elimination over K."""
    n = len(A)
    k = len(Bc[0]) if Bc else 0
    M = [list(A[i]) + list(Bc[i]) for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if not K.is_zero(M[r][c]))
        M[c], M[p] = M[p], M[c]
        inv = K.one / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and not K.is_zero(M[r][c]):
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def det(A, K):
    n = len(A)
    if n == 0:
        return K.one
    M = [list(r) for r in A]
    d = K.one
    for c in range(n):
        p = next((r for r in range(c, n) if not K.is_zero(M[r][c])), None)
        if p is None:
            return K.zero
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d = d * M[c][c]
        inv = K.one / M[c][c]
        for r in range(c + 1, n):
            if not K.is_zero(M[r][c]):
                f = M[r][c] * inv
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def inverse(A, K):
    n = len(A)
    I = [[K.one if i == j else K.zero for j in range(n)] for i in range(n)]
    return solve(A, I, K)


def perm_sign(seq):
    """sign of the permutation taking sorted(seq) to seq."""
    s, a = 1, list(seq)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] > a[j]:
                s = -s
    return s


# ----------------------------------------------------------------------------- the forms


def pfaffian(A, K):
    n = len(A)
    if n == 0:
        return {0: K.one}
    if n % 2:
        return {}
    out = {}
    for j in range(1, n):
        if not A[0][j]:
            continue
        idx = [k for k in range(1, n) if k != j]
        sub = [[A[a][b] for b in idx] for a in idx]
        term = wedge(A[0][j], pfaffian(sub, K), K)
        out = add(out, term if j % 2 == 1 else scale(term, -K.one, K), K)
    return out


def network(G, t, lam, H, K):
    """Currents y[e][i] of G at times t (elements of K) with sources lam (non-root vertices)."""
    g = G.nv - 1
    if H == 0:
        return [[] for _ in range(G.ne)]
    inv_t = [K.one / te for te in t]
    L = [[K.zero] * g for _ in range(g)]
    for e, (a, b) in enumerate(G.edges):
        c = inv_t[e]
        if a < g:
            L[a][a] += c
        if b < g:
            L[b][b] += c
        if a < g and b < g:
            L[a][b] -= c
            L[b][a] -= c
    phi = solve(L, [[lam[v][i] for i in range(H)] for v in range(g)], K) + [[K.zero] * H]
    return [[(phi[a][i] - phi[b][i]) * inv_t[e] for i in range(H)] for e, (a, b) in enumerate(G.edges)]


def omega(G, t, lam, H, T, K, C=None):
    """(W, U, y):  Omega_G = U^{-T/2} W,  W = U^{-H} Pf(A)^T ^ prod_{i,r} psi^i_r  (forms over K)."""
    C = G.cycle_matrix() if C is None else C
    n, N = len(C), G.ne
    y = network(G, t, lam, H, K)
    M = [[sum((t[e] * C[r][e] * C[s][e] for e in range(N) if C[r][e] and C[s][e]), K.zero)
          for s in range(n)] for r in range(n)]
    U = det(M, K)
    W = {0: K.one / U ** H if H else K.one}
    if T == 1:
        if n % 2:
            return {}, U, y
        Mi = inverse(M, K)
        dM = [[one_form([kc(K, C[r][e] * C[s][e]) for e in range(N)], K) for s in range(n)] for r in range(n)]
        A = [[{} for _ in range(n)] for _ in range(n)]
        half = kc(K, Fr(-1, 2))
        for r in range(n):
            for s in range(r + 1, n):
                acc = {}
                for a in range(n):
                    for b in range(n):
                        if not K.is_zero(Mi[a][b]):
                            acc = add(acc, scale(wedge(dM[r][a], dM[b][s], K), Mi[a][b] * half, K), K)
                A[r][s] = acc
                A[s][r] = scale(acc, -K.one, K)
        W = wedge(W, pfaffian(A, K), K)
    elif T != 0:
        raise ValueError("T in {0,1}")
    for i in range(H):
        for r in range(n):
            W = wedge(W, one_form([kc(K, C[r][e]) * y[e][i] for e in range(N)], K), K)
    return W, U, y


def iota_E(f, t, K):
    """contraction with E = sum_e t_e d/dt_e."""
    out = {}
    for m, c in f.items():
        bits = [e for e in range(64) if m >> e & 1]
        for p, e in enumerate(bits):
            v = c * t[e]
            if p % 2:
                v = -v
            mm = m ^ (1 << e)
            out[mm] = out[mm] + v if mm in out else v
    return {m: v for m, v in out.items() if not K.is_zero(v)}


# ----------------------------------------------------------------------------- univariate helpers


def order_and_lead(f, K):
    """f in QQ(x): (ord_x f, leading coefficient) ; f = 0 -> (None, 0)."""
    if K.is_zero(f):
        return None, QQ(0)
    nt = sorted(f.numer.terms())
    dt = sorted(f.denom.terms())
    (pn,), cn = nt[0]
    (pd,), cd = dt[0]
    return pn - pd, QQ(cn) / QQ(cd)


def value_and_derivative(f, K):
    """f in QQ(s), regular at 0: (f(0), f'(0))."""
    def c01(p):
        d = dict(p.terms())
        return QQ(d.get((0,), 0)), QQ(d.get((1,), 0))
    p0, p1 = c01(f.numer)
    q0, q1 = c01(f.denom)
    return p0 / q0, (p1 * q0 - p0 * q1) / (q0 * q0)


# ----------------------------------------------------------------------------- graphs


def loops(nv, edges):
    return len(edges) - nv + 1


def components(vertices, edges):
    parent = {v: v for v in vertices}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return len({find(v) for v in vertices})


def locally_admissible(nv, edges, D):
    """(D-1)|I_S| <= D|V_S| - D - 1 for every induced S with edges, equality for S = V."""
    if (D - 1) * len(edges) != D * nv - D - 1:
        return False
    for k in range(2, nv + 1):
        for S in itertools.combinations(range(nv), k):
            Ss = set(S)
            IS = [e for e in edges if e[0] in Ss and e[1] in Ss]
            if IS and (D - 1) * len(IS) > D * k - D - 1:
                return False
    return True


def canon(nv, edges, root=None):
    """canonical form of a multigraph (unordered edges) under vertex permutations fixing root."""
    others = [v for v in range(nv) if v != root]
    best = None
    deg = [0] * nv
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    for perm in itertools.permutations(others):
        # perm[i] = old vertex placed at new position i; prune by nonincreasing degree
        if any(deg[perm[i]] < deg[perm[i + 1]] for i in range(len(perm) - 1)):
            continue
        new = {old: i for i, old in enumerate(perm)}
        if root is not None:
            new[root] = nv - 1
        key = tuple(sorted(tuple(sorted((new[a], new[b]))) for a, b in edges))
        if best is None or key < best:
            best = key
    return best


@functools.lru_cache(maxsize=None)
def enumerate_admissible(D, n):
    """connected loopless admissible multigraphs (unrooted) with n loops, up to isomorphism."""
    nv = (D - 1) * n + 2
    N = D * n + 1
    pairs = list(itertools.combinations(range(nv), 2))
    seen = set()
    out = []
    for combo in itertools.combinations_with_replacement(pairs, N):
        deg = [0] * nv
        for a, b in combo:
            deg[a] += 1
            deg[b] += 1
        if min(deg) == 0 or (n >= 1 and min(deg) < 2):
            continue
        if deg != sorted(deg, reverse=True):
            continue
        if components(range(nv), combo) != 1:
            continue
        if not locally_admissible(nv, combo, D):
            continue
        key = canon(nv, combo)
        if key not in seen:
            seen.add(key)
            out.append((nv, key))
    return tuple(out)


@functools.lru_cache(maxsize=None)
def composites(D, n):
    """rooted composite graphs (N = Dn+2, |V| = (D-1)n+3) obtained by inserting an admissible graph
    into a vertex of an admissible rooted graph; returns sorted list of canonical (nv, edges) with root nv-1."""
    adm = {m: enumerate_admissible(D, m) for m in range(n + 1)}
    found = set()
    for l_in in range(n + 1):
        for (nvi, Ei) in adm[l_in]:
            for (nvo, Eo) in adm[n - l_in]:
                for ro in range(nvo):
                    for w in range(nvo):        # w = vertex of the outer graph replaced by the inner one
                        roots_in = range(nvi) if w == ro else [None]
                        for ri in roots_in:
                            omap, k = {}, nvi
                            for v in range(nvo):
                                if v != w:
                                    omap[v] = k
                                    k += 1
                            ends = [(j, s) for j, e in enumerate(Eo) for s in (0, 1) if e[s] == w]
                            for att in itertools.product(range(nvi), repeat=len(ends)):
                                Eg = [tuple(e) for e in Ei]
                                Eo2 = [[omap.get(a), omap.get(b)] for a, b in Eo]
                                for (j, s), x in zip(ends, att):
                                    Eo2[j][s] = x
                                Eg += [tuple(e) for e in Eo2]
                                if any(a == b for a, b in Eg):
                                    continue
                                root = ri if w == ro else omap[ro]
                                found.add((k, canon(k, Eg, root)))
    return tuple(sorted(found))


def random_labelled(nv, edges, rng):
    """random vertex labelling (root stays nv-1), random orientations, random edge order -> htk Graph."""
    perm = list(range(nv - 1))
    rng.shuffle(perm)
    lab = {v: perm[v] for v in range(nv - 1)}
    lab[nv - 1] = nv - 1
    E = [(lab[a], lab[b]) if rng.random() < 0.5 else (lab[b], lab[a]) for a, b in edges]
    rng.shuffle(E)
    return Graph(nv, E)


# ----------------------------------------------------------------------------- faces


def faces(G, D, saturated_only=True):
    """connected vertex-induced edge sets A = I_S (2 <= |S| < |V|) as sorted edge lists;
    saturated: |A| = D l(A) + 1."""
    out = []
    for k in range(2, G.nv):
        for S in itertools.combinations(range(G.nv), k):
            Ss = set(S)
            A = [e for e, (a, b) in enumerate(G.edges) if a in Ss and b in Ss]
            if not A or components(S, [G.edges[e] for e in A]) != 1:
                continue
            l = len(A) - k + 1
            if saturated_only and len(A) != D * l + 1:
                continue
            out.append(A)
    return out


def tree_chi(X):
    """sign det B_X^T for a tree X (n = 0), 1 otherwise (cycle basis chosen positive)."""
    if X.ne - X.nv + 1 > 0:
        return 1
    B = X.incidence()
    M = [[QQ(B[e][v]) for e in range(X.ne)] for v in range(X.nv - 1)]
    d = det(M, QQ)
    return 1 if d > 0 else -1


class Face:
    """inner graph G_A (vertices V_A in label order, root r_A = max V_A) and outer graph G/A
    (vertices (V minus V_A) + {r_A} in label order, collapsed vertex at the position of r_A)."""

    def __init__(self, G, A):
        self.G, self.A = G, sorted(A)
        Aset = set(self.A)
        self.out = [e for e in range(G.ne) if e not in Aset]
        VA = sorted({v for e in self.A for v in G.edges[e]})
        self.VA = VA
        self.rA = max(VA)
        self.mapA = {v: i for i, v in enumerate(VA)}
        self.GA = Graph(len(VA), [(self.mapA[G.edges[e][0]], self.mapA[G.edges[e][1]]) for e in self.A])
        VO = sorted([v for v in range(G.nv) if v not in set(VA)] + [self.rA])
        self.VO = VO
        self.mapO = {v: i for i, v in enumerate(VO)}
        col = lambda v: self.mapO[self.rA] if v in set(VA) else self.mapO[v]
        self.GO = Graph(len(VO), [(col(G.edges[e][0]), col(G.edges[e][1])) for e in self.out])
        self.ell = len(self.A) - len(VA) + 1
        self.n = G.ne - G.nv + 1
        # shuffle signs
        self.eps = perm_sign(self.A + self.out)
        root = G.nv - 1
        newV = [v for v in VA if v != self.rA] + [v for v in VO if v != root]
        self.piV = perm_sign(newV)
        self.vertex_induced = all(not (a in set(VA) and b in set(VA)) for e, (a, b) in enumerate(G.edges)
                                  if e not in Aset)

    def sigma_pred(self, H, T):
        """predicted sign in  Omega_G|_{F_A} = sigma_A Omega_A ^ Omega_{G/A}  (htk kernels: a tree X has
        Omega_X = 1, i.e. the orientation factor chi_X = sign det B_X^T is not absorbed by a cycle row)."""
        D = H + T
        l, n = self.ell, self.n
        x = self.eps * self.piV * (-1) ** (l * (self.GO.nv - 1)) * tree_chi(self.GA) * tree_chi(self.GO)
        return (-1) ** ((H * (H - 1) // 2) * l * (n - l)) * x ** D

    def orient(self):
        """boundary orientation of F_A relative to (Delta_A, iota) x (Delta_out, iota)."""
        return self.eps * (-1) ** (len(self.A) + 1)

    def s_pred(self, H, T):
        return self.orient() * self.sigma_pred(H, T)

    def inner_sources(self, lam, y_out, H):
        """lam^A_v = lam_v - sum_{f not in A} B_fv y_f  (v in V_A minus r_A); y_out indexed by GO edges."""
        G = self.G
        out = []
        for v in self.VA:
            if v == self.rA:
                continue
            row = list(lam[v]) if v < G.nv - 1 else None
            for j, f in enumerate(self.out):
                a, b = G.edges[f]
                for i in range(H):
                    if a == v:
                        row[i] = row[i] - y_out[j][i]
                    if b == v:
                        row[i] = row[i] + y_out[j][i]
            out.append(row)
        return out

    def outer_sources(self, lam, H, zero):
        G = self.G
        out = []
        for v in self.VO:
            if v == G.nv - 1:
                continue
            if v == self.rA:
                out.append([sum((lam[u][i] for u in self.VA), zero) for i in range(H)])
            else:
                out.append(list(lam[v]))
        return out
