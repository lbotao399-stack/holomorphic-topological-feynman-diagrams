"""v10 library: own multigraph tools (no import of code/htk or subject modules outside subject/verification).

Multigraph: (nv, edges), vertices 0..nv-1, edges list of (a, b), a != b (loopless), parallel edges allowed.
  canon            individualization-refinement certificate (min over IR leaves of the sorted relabelled edge list)
  two_connected    2-connected loopless multigraph with |E| >= 2
  enumerate_frak   all of frak G (2-connected loopless, |E| >= 2) up to |E| <= Emax, by open ear augmentation
  sp_succ          one-step S / P successors (def:reach-system), as canonical certificates
  Lab              labelled states: vertex names kept, edge = (endpoints, original edge set, alpha label)
  k4_minor         deletion-contraction search with memo (definition of minor)
  triconnected     Tutte split components by brute-force split pairs, then merge bonds / polygons
"""
import itertools
import random
from collections import Counter


# ------------------------------------------------------------------ canonical form
def _refine(nv, adj, col):
    """adj: list of dict w -> multiplicity. col: list of ints. Returns stable refined colouring (ranks)."""
    while True:
        sig = [(col[v], tuple(sorted((col[w], m) for w, m in adj[v].items()))) for v in range(nv)]
        keys = sorted(set(sig))
        rank = {k: i for i, k in enumerate(keys)}
        new = [rank[s] for s in sig]
        if len(keys) == len(set(col)):
            return new
        col = new


def canon(nv, edges, vcol=None):
    """canonical certificate (nv, sorted edge tuple[, sorted colour tuple]) of a (vertex-coloured) multigraph."""
    adj = [dict() for _ in range(nv)]
    for a, b in edges:
        adj[a][b] = adj[a].get(b, 0) + 1
        adj[b][a] = adj[b].get(a, 0) + 1
    base = [(0 if vcol is None else vcol[v], sum(adj[v].values())) for v in range(nv)]
    keys = sorted(set(base))
    col = _refine(nv, adj, [keys.index(x) for x in base])
    best = [None]

    def search(col):
        cells = {}
        for v, c in enumerate(col):
            cells.setdefault(c, []).append(v)
        target = None
        for c in sorted(cells):
            if len(cells[c]) > 1:
                target = c
                break
        if target is None:
            cert = tuple(sorted((min(col[a], col[b]), max(col[a], col[b])) for a, b in edges))
            if vcol is not None:
                cert = (cert, tuple(sorted((col[v], vcol[v]) for v in range(nv))))
            if best[0] is None or cert < best[0]:
                best[0] = cert
            return
        for v in cells[target]:
            c2 = [2 * c + (0 if u == v else 1) for u, c in enumerate(col)]
            ks = sorted(set(c2))
            c2 = [ks.index(x) for x in c2]
            search(_refine(nv, adj, c2))
    search(col)
    return (nv, best[0])


def from_cert(cert):
    """uncoloured certificates only."""
    nv, c = cert
    return nv, list(c)


# ------------------------------------------------------------------ connectivity
def components(nv, edges, removed=()):
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    rem = set(removed)
    for a, b in edges:
        if a in rem or b in rem:
            continue
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return len({f(v) for v in range(nv) if v not in rem})


def two_connected(nv, edges):
    if len(edges) < 2 or nv < 2:
        return False
    if any(a == b for a, b in edges):
        return False
    if components(nv, edges) != 1:
        return False
    if nv == 2:
        return True
    return all(components(nv, edges, (v,)) == 1 for v in range(nv))


def cyclomatic(nv, edges):
    return len(edges) - nv + components(nv, edges)


def degrees(nv, edges):
    d = [0] * nv
    for a, b in edges:
        d[a] += 1
        d[b] += 1
    return d


def is_simple(edges):
    s = [frozenset(e) for e in edges]
    return len(set(s)) == len(s)


# ------------------------------------------------------------------ enumeration of frak G
def enumerate_frak(Emax):
    """dict E -> {cert: (nv, edges)} of all 2-connected loopless multigraphs with 2 <= |E| <= Emax.
    Seeds: cycles C_k (C_2 = B_2); step: add an ear (path of length L >= 1 between distinct vertices)."""
    by = {E: {} for E in range(2, Emax + 1)}
    for k in range(2, Emax + 1):
        ed = [(i, (i + 1) % k) for i in range(k)]
        c = canon(k, ed)
        by[k][c] = (k, ed)
    for E in range(2, Emax + 1):
        for c, (nv, ed) in list(by[E].items()):
            for u, w in itertools.combinations(range(nv), 2):
                for L in range(1, Emax - E + 1):
                    path = [u] + list(range(nv, nv + L - 1)) + [w]
                    ed2 = ed + [(path[i], path[i + 1]) for i in range(L)]
                    nv2 = nv + L - 1
                    c2 = canon(nv2, ed2)
                    if c2 not in by[E + L]:
                        by[E + L][c2] = (nv2, ed2)
    return by


# ------------------------------------------------------------------ unlabelled S / P moves
def sp_moves(nv, edges):
    """list of (kind, data, nv', edges') for every S_v and every P_ef (as ordered pair of edge indices)."""
    out = []
    N = len(edges)
    inc = [[] for _ in range(nv)]
    for i, (a, b) in enumerate(edges):
        inc[a].append(i)
        inc[b].append(i)
    if nv >= 3:
        for v in range(nv):
            if len(inc[v]) == 2:
                e1, e2 = inc[v]
                u = edges[e1][0] if edges[e1][1] == v else edges[e1][1]
                w = edges[e2][0] if edges[e2][1] == v else edges[e2][1]
                if u != w:
                    rest = [edges[i] for i in range(N) if i not in (e1, e2)] + [(u, w)]
                    rl = {x: (x if x < v else x - 1) for x in range(nv) if x != v}
                    out.append(("S", v, nv - 1, [(rl[a], rl[b]) for a, b in rest]))
    if N >= 3:
        for i in range(N):
            for j in range(N):
                if i != j and frozenset(edges[i]) == frozenset(edges[j]):
                    out.append(("P", (i, j), nv, [edges[k] for k in range(N) if k != j]))
    return out


def sp_succ(nv, edges):
    return {canon(nv2, ed2) for _, _, nv2, ed2 in sp_moves(nv, edges)}


# ------------------------------------------------------------------ labelled states
class Lab:
    """labelled S/P state. verts: frozenset of original vertex names; edges: tuple of (a, b, oset, lab) with a<b,
    oset frozenset of original edge indices, lab tuple of ints of length N+1 (coefficients of alpha_0..alpha_{N-1}, q)."""

    def __init__(self, verts, edges):
        self.verts = frozenset(verts)
        # total order (frozenset comparison is the subset order, not total): sort by the sorted edge-index tuple
        self.edges = tuple(sorted(edges, key=lambda e: (e[0], e[1], tuple(sorted(e[2])), e[3])))

    @staticmethod
    def start(nv, edges):
        N = len(edges)
        es = []
        for i, (a, b) in enumerate(edges):
            lab = [0] * (N + 1)
            lab[i] = 1
            es.append((min(a, b), max(a, b), frozenset([i]), tuple(lab)))
        return Lab(range(nv), es)

    def key(self):
        return (self.verts, self.edges)

    def move_list(self):
        """descriptors: ("S", v, i1, i2, u, w) for S_v; ("P", i, j) for every unordered parallel pair."""
        out = []
        N = len(self.edges)
        inc = {v: [] for v in self.verts}
        bund = {}
        for i, (a, b, _, _) in enumerate(self.edges):
            inc[a].append(i)
            inc[b].append(i)
            bund.setdefault((a, b), []).append(i)
        if len(self.verts) >= 3:
            for v in sorted(self.verts):
                if len(inc[v]) == 2:
                    i1, i2 = inc[v]
                    a1, b1 = self.edges[i1][:2]
                    a2, b2 = self.edges[i2][:2]
                    u = a1 if b1 == v else b1
                    w = a2 if b2 == v else b2
                    if u != w:
                        out.append(("S", v, i1, i2, u, w))
        if N >= 3:
            for key, lst in bund.items():
                for i, j in itertools.combinations(lst, 2):
                    out.append(("P", i, j))
        return out

    def apply(self, d):
        """returns (name, beta, newstate); beta = ((num1, num2), (den,)) labels of the Beta factor."""
        N = len(self.edges)
        if d[0] == "S":
            _, v, i1, i2, u, w = d
            l1, l2 = self.edges[i1][3], self.edges[i2][3]
            o1, o2 = self.edges[i1][2], self.edges[i2][2]
            lab = tuple(x + y for x, y in zip(l1, l2))
            ne = [self.edges[k] for k in range(N) if k not in (i1, i2)]
            ne.append((min(u, w), max(u, w), o1 | o2, lab))
            return ("S", v), ((l1, l2), (lab,)), Lab(self.verts - {v}, ne)
        _, i, j = d
        a1, b1, o1, l1 = self.edges[i]
        o2, l2 = self.edges[j][2], self.edges[j][3]
        q = [0] * len(l1)
        q[-1] = 1
        lab = tuple(x + y - z for x, y, z in zip(l1, l2, q))
        m1 = tuple(z - x for x, z in zip(l1, q))
        m2 = tuple(z - y for y, z in zip(l2, q))
        dd = tuple(x + y for x, y in zip(m1, m2))
        ne = [self.edges[k] for k in range(N) if k not in (i, j)]
        ne.append((a1, b1, o1 | o2, lab))
        return ("P", (o1, o2)), ((m1, m2), (dd,)), Lab(self.verts, ne)

    def moves(self):
        return [self.apply(d) for d in self.move_list()]

    def nv(self):
        return len(self.verts)

    def plain(self):
        vs = sorted(self.verts)
        rl = {v: i for i, v in enumerate(vs)}
        return len(vs), [(rl[a], rl[b]) for a, b, _, _ in self.edges]


def reduce_random(nv, edges, rng):
    """one random S/P order to the irreducible state; returns (final Lab, list of moves, list of beta factors)."""
    st = Lab.start(nv, edges)
    path, betas = [], []
    while True:
        mv = st.move_list()
        if not mv:
            return st, path, betas
        name, beta, st = st.apply(mv[rng.randrange(len(mv))])
        path.append(name)
        betas.append(beta)


# ------------------------------------------------------------------ K4 minor (definition: deletions, contractions)
_K4MEMO = {}


def _simplify(nv, edges):
    s = set()
    for a, b in edges:
        if a != b:
            s.add((min(a, b), max(a, b)))
    used = sorted({v for e in s for v in e})
    rl = {v: i for i, v in enumerate(used)}
    return len(used), sorted((rl[a], rl[b]) for a, b in s)


def k4_minor(nv, edges):
    nv, ed = _simplify(nv, edges)
    return _k4(nv, ed)


def _k4(nv, ed):
    if nv < 4 or len(ed) < 6:
        return False
    c = canon(nv, ed)
    if c in _K4MEMO:
        return _K4MEMO[c]
    es = set(ed)
    res = False
    if nv == 4 and len(ed) == 6:
        res = True
    else:
        # vertices of degree <= 1 lie in no minimal model: deleting them is a deletion step
        d = degrees(nv, ed)
        low = [v for v in range(nv) if d[v] <= 1]
        if low:
            keep = [e for e in ed if e[0] not in low and e[1] not in low]
            res = _k4(*_simplify(nv, keep))
        else:
            for (a, b) in ed:                       # contractions
                ne = [(a if x == b else x, a if y == b else y) for x, y in ed if (x, y) != (a, b)]
                if _k4(*_simplify(nv, ne)):
                    res = True
                    break
            if not res:
                for (a, b) in ed:                   # deletions
                    ne = [e for e in ed if e != (a, b)]
                    if _k4(*_simplify(nv, ne)):
                        res = True
                        break
    _K4MEMO[c] = res
    return res


# ------------------------------------------------------------------ triconnected components (Tutte / SPQR)
def _sep_classes(comp, x, y):
    """comp: list of (eid, a, b). Separation classes of the edges w.r.t. {x, y}."""
    par = {}

    def f(k):
        while par[k] != k:
            par[k] = par[par[k]]
            k = par[k]
        return k
    for e in comp:
        par[e[0]] = e[0]
    at = {}
    for eid, a, b in comp:
        for v in (a, b):
            if v not in (x, y):
                at.setdefault(v, []).append(eid)
    for v, lst in at.items():
        for k in lst[1:]:
            ra, rb = f(lst[0]), f(k)
            if ra != rb:
                par[ra] = rb
    cl = {}
    for e in comp:
        cl.setdefault(f(e[0]), []).append(e)
    return list(cl.values())


def triconnected(nv, edges):
    """returns list of nodes (type, comp) with comp list of (eid, a, b); real edge ids 0..N-1, virtual ids >= N."""
    N = len(edges)
    comps = [[(i, a, b) for i, (a, b) in enumerate(edges)]]
    nxt = [N]
    done = []
    while comps:
        K = comps.pop()
        if len(K) < 4:
            done.append(K)
            continue
        vs = sorted({v for _, a, b in K for v in (a, b)})
        split = None
        inc = {}
        for e in K:
            inc.setdefault(e[1], []).append(e)
            inc.setdefault(e[2], []).append(e)
        for v in vs:                                   # fast path: degree-2 vertex with distinct neighbours
            if len(inc[v]) == 2:
                e1, e2 = inc[v]
                u = e1[1] if e1[2] == v else e1[2]
                w = e2[1] if e2[2] == v else e2[2]
                if u != w:
                    split = (u, w, [e1, e2])
                    break
        if split is None:                              # fast path: parallel bundle with >= 2 other edges
            bund = {}
            for e in K:
                bund.setdefault(frozenset(e[1:]), []).append(e)
            for key, lst in bund.items():
                if len(lst) >= 2 and len(K) - len(lst) >= 2:
                    x, y = sorted(key)
                    split = (x, y, lst)
                    break
        for x, y in ([] if split else itertools.combinations(vs, 2)):
            cls = _sep_classes(K, x, y)
            if len(cls) < 2:
                continue
            cls.sort(key=len)
            # choose a union E1 of classes with |E1| >= 2 and |E \ E1| >= 2
            for r in range(1, len(cls)):
                for sub in itertools.combinations(range(len(cls)), r):
                    E1 = [e for k in sub for e in cls[k]]
                    if len(E1) >= 2 and len(K) - len(E1) >= 2:
                        split = (x, y, E1)
                        break
                if split:
                    break
            if split:
                break
        if split is None:
            done.append(K)
            continue
        x, y, E1 = split
        ids = {e[0] for e in E1}
        E2 = [e for e in K if e[0] not in ids]
        vid = nxt[0]
        nxt[0] += 1
        comps.append(E1 + [(vid, x, y)])
        comps.append(E2 + [(vid, x, y)])

    def typ(K):
        vs = {v for _, a, b in K for v in (a, b)}
        if len(vs) == 2:
            return "P"
        d = Counter(v for _, a, b in K for v in (a, b))
        if all(c == 2 for c in d.values()) and len(K) == len(vs):
            return "S"
        return "R"
    nodes = [[typ(K), K] for K in done]
    changed = True
    while changed:
        changed = False
        for i, j in itertools.combinations(range(len(nodes)), 2):
            if nodes[i][0] != nodes[j][0] or nodes[i][0] == "R":
                continue
            vi = {e[0] for e in nodes[i][1] if e[0] >= N}
            vj = {e[0] for e in nodes[j][1] if e[0] >= N}
            sh = vi & vj
            if sh:
                s = sh.pop()
                K = [e for e in nodes[i][1] if e[0] != s] + [e for e in nodes[j][1] if e[0] != s]
                nodes[i] = [nodes[i][0], K]
                del nodes[j]
                changed = True
                break
    return nodes, N


def spqr_tree(nv, edges):
    nodes, N = triconnected(nv, edges)
    owner = {}
    for k, (_, K) in enumerate(nodes):
        for e in K:
            if e[0] >= N:
                owner.setdefault(e[0], []).append(k)
    tadj = {k: set() for k in range(len(nodes))}
    for vid, ks in owner.items():
        assert len(ks) == 2, (vid, ks)
        tadj[ks[0]].add(ks[1])
        tadj[ks[1]].add(ks[0])
    return nodes, tadj, N


def skeleton_cert(K):
    vs = sorted({v for _, a, b in K for v in (a, b)})
    rl = {v: i for i, v in enumerate(vs)}
    return canon(len(vs), [(rl[a], rl[b]) for _, a, b in K])


# ------------------------------------------------------------------ worklist normal form (linear time)
def nf_worklist(nv, edges):
    """S/P reduction with worklists; returns (nv_C, |E_C|, moves, ops). ops counts elementary dictionary updates."""
    ops = 0
    adj = [dict() for _ in range(nv)]   # adj[v][w] = multiplicity
    deg = [0] * nv
    for a, b in edges:
        adj[a][b] = adj[a].get(b, 0) + 1
        adj[b][a] = adj[b].get(a, 0) + 1
        deg[a] += 1
        deg[b] += 1
        ops += 1
    alive = [True] * nv
    nV, nE = nv, len(edges)
    wl2 = [v for v in range(nv) if deg[v] == 2]
    wlp = [(a, b) for a in range(nv) for b, m in adj[a].items() if a < b and m >= 2]
    ops += nv
    moves = 0
    while True:
        progressed = False
        while wlp and nE >= 3:
            a, b = wlp.pop()
            ops += 1
            if not (alive[a] and alive[b]) or adj[a].get(b, 0) < 2:
                continue
            adj[a][b] -= 1
            adj[b][a] -= 1
            deg[a] -= 1
            deg[b] -= 1
            nE -= 1
            moves += 1
            ops += 4
            if adj[a][b] >= 2:
                wlp.append((a, b))
            for x in (a, b):
                if deg[x] == 2:
                    wl2.append(x)
            progressed = True
        while wl2 and nV >= 3:
            v = wl2.pop()
            ops += 1
            if not alive[v] or deg[v] != 2 or len(adj[v]) != 2:
                continue
            u, w = list(adj[v])
            del adj[u][v]
            del adj[w][v]
            alive[v] = False
            adj[u][w] = adj[u].get(w, 0) + 1
            adj[w][u] = adj[w].get(u, 0) + 1
            nV -= 1
            nE -= 1
            moves += 1
            ops += 6
            if adj[u][w] >= 2:
                wlp.append((min(u, w), max(u, w)))
            progressed = True
            break
        if not progressed:
            break
    return nV, nE, moves, ops


def random_2conn(rng, nE_target, cores=()):
    """random 2-connected multigraph: start from a random core (or a cycle), random ears / subdivisions / parallels."""
    if cores:
        nv, ed = rng.choice(cores)
        ed = list(ed)
    else:
        k = rng.randint(2, 4)
        nv, ed = k, [(i, (i + 1) % k) for i in range(k)]
    while len(ed) < nE_target:
        r = rng.random()
        if r < 0.35:      # subdivide an edge
            i = rng.randrange(len(ed))
            a, b = ed[i]
            ed[i] = (a, nv)
            ed.append((nv, b))
            nv += 1
        elif r < 0.6:     # parallel edge
            a, b = rng.choice(ed)
            ed.append((a, b))
        else:             # ear between two distinct vertices
            u, w = rng.sample(range(nv), 2)
            L = rng.randint(1, 3)
            path = [u] + list(range(nv, nv + L - 1)) + [w]
            ed += [(path[i], path[i + 1]) for i in range(L)]
            nv += L - 1
    return nv, ed


# ------------------------------------------------------------------ exact kernel forms (T <= 1), own Wick moment
from fractions import Fraction as _Fr  # noqa: E402


def _vl():
    import os
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import vlib
    return vlib


def _pwedge(a, b, wsign):
    """forms with xi-polynomial coefficients: dict (mask, mono) -> coeff; mono sorted tuple of xi indices."""
    out = {}
    for (ma, pa), ca in a.items():
        for (mb, pb), cb in b.items():
            if ma & mb:
                continue
            v = ca * cb
            if wsign(ma, mb) < 0:
                v = -v
            k = (ma | mb, tuple(sorted(pa + pb)))
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


class KForm:
    """Exact data at rational t (Fractions) for def:network, def:cycles, def:forms, def:kernel.
    Sources are full vertex vectors (sum 0); the grounded vector drops the root (B^T y = lambda on V minus root).
    R(kappa): real Gaussian moment, G = i^n R, by the Wick realisation delta psi = c (dM xi), xi ~ N(0, M^-1), c^2 = -1/2:
    R = sum_K (1/2)^{|K|/2} E[ wedge_r (r in K ? (dM xi)_r : psibar_r) ]."""

    def __init__(self, nv, edges, t, root=None):
        VL = _vl()
        self.VL = VL
        G = VL.Graph(nv, edges, root)
        self.Gr = G
        self.nv, self.N = nv, G.N
        B = G.incidence()
        C = G.cycle_matrix()
        self.B, self.C, self.n = B, C, len(C)
        self.t = t
        N, V1, n = G.N, nv - 1, len(C)
        tinv = [1 / x for x in t]
        Lam = [[sum(B[e][a] * tinv[e] * B[e][b] for e in range(N)) for b in range(V1)] for a in range(V1)]
        Li = VL.inv(Lam)
        self.Pm = [[tinv[e] * sum(B[e][a] * Li[a][b] for a in range(V1)) for b in range(V1)] for e in range(N)]
        M = [[sum(C[r][e] * t[e] * C[s][e] for e in range(N)) for s in range(n)] for r in range(n)]
        self.M = M
        self.U = VL.det(M) if n else 1
        self.Minv = VL.inv(M) if n else []
        self.dM = [[{1 << e: C[r][e] * C[s][e] for e in range(N) if C[r][e] * C[s][e] != 0} for s in range(n)]
                   for r in range(n)]
        self._mom = {}

    def ground(self, lam):
        r = self.Gr.root
        assert sum(lam) == 0
        return [lam[v] for v in range(self.nv) if v != r]

    def current(self, lam):
        g = self.ground(lam)
        return [sum(self.Pm[e][b] * g[b] for b in range(len(g))) for e in range(self.N)]

    def rows(self, y):
        return [{1 << e: self.C[r][e] * y[e] for e in range(self.N) if self.C[r][e] * y[e] != 0} for r in range(self.n)]

    def moment(self, mono):
        if mono in self._mom:
            return self._mom[mono]
        if len(mono) == 0:
            v = _Fr(1)
        elif len(mono) % 2:
            v = _Fr(0)
        else:
            a = mono[0]
            v = _Fr(0)
            rest = mono[1:]
            for k in range(len(rest)):
                v += self.Minv[a][rest[k]] * self.moment(rest[:k] + rest[k + 1:])
        self._mom[mono] = v
        return v

    def Rform(self, kappa=None, wick=False):
        """R with G = i^n R. kappa None and not wick: R = (-1)^{n/2} Pf(A), A = -1/2 dM M^-1 ^ dM (vlib.pfaff);
        else the Wick moment."""
        n = self.n
        if kappa is None and not wick:
            VL = self.VL
            if n % 2:
                return {}
            A = [[{} for _ in range(n)] for _ in range(n)]
            for r in range(n):
                for s in range(n):
                    acc = {}
                    for a in range(n):
                        for b in range(n):
                            if self.Minv[a][b] != 0:
                                acc = VL.fadd(acc, VL.wedge(VL.fscale(self.dM[r][a], self.Minv[a][b]), self.dM[b][s]))
                    A[r][s] = VL.fscale(acc, _Fr(-1, 2))
            return VL.fscale(VL.pfaff(A), (-1) ** (n // 2))
        pb = self.rows(self.current(kappa)) if kappa is not None else [{} for _ in range(n)]
        acc = {(0, ()): _Fr(1)}
        for r in range(n):
            fac = {(m, ()): c for m, c in pb[r].items()}
            for s in range(n):
                for m, c in self.dM[r][s].items():
                    fac[(m, (s,))] = fac.get((m, (s,)), 0) + c
            acc = _pwedge(acc, fac, self.VL.wsign)
            if not acc:
                return {}
        out = {}
        for (m, mono), c in acc.items():
            if len(mono) % 2:
                continue
            v = c * self.moment(mono) * _Fr(1, 2 ** (len(mono) // 2))
            if v != 0:
                out[m] = out.get(m, 0) + v
        return {k: v for k, v in out.items() if v != 0}

    def W(self, lams, kappa=None, T=1):
        """W = R ^ prod_{i (outer), r (inner)} psi^i_r  (T=1);  W = prod psi (T=0)."""
        VL = self.VL
        if T == 1 and kappa is None:
            if not hasattr(self, "_R0"):
                self._R0 = self.Rform(None)
            out = self._R0
        else:
            out = self.Rform(kappa) if T == 1 else {0: _Fr(1)}
        for lam in lams:
            for row in self.rows(self.current(lam)):
                out = VL.wedge(out, row)
                if not out:
                    return {}
        return out


def series_classes(C, N, bridges=None):
    """classes of edges with C columns equal up to sign (non-bridges: nonzero column)."""
    cls = {}
    for e in range(N):
        col = tuple(C[r][e] for r in range(len(C)))
        if not any(col):
            continue
        first = next(x for x in col if x != 0)
        key = col if first > 0 else tuple(-x for x in col)
        cls.setdefault(key, []).append(e)
    return list(cls.values())


def loops_edges(nv, edges, S):
    """cycle rank of the edge subset S and its number of components (with edges)."""
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    r = 0
    for e in S:
        a, b = edges[e]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
            r += 1
    vs = {v for e in S for v in edges[e]}
    comps = len({f(v) for v in vs})
    return len(S) - r, comps


def edge_components(nv, edges, S):
    par = {}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for e in S:
        for v in edges[e]:
            par.setdefault(v, v)
    for e in S:
        a, b = edges[e]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    comp = {}
    for v in par:
        comp.setdefault(f(v), set()).add(v)
    return list(comp.values())


def bridges(nv, edges):
    out = []
    for i in range(len(edges)):
        rest = [edges[j] for j in range(len(edges)) if j != i]
        if components(nv, rest) > components(nv, edges):
            out.append(i)
    return out
