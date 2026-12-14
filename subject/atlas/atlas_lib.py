"""Admissible graphs on C^H x R^T, D = H + T: enumeration, canonical certificate, flags.

(D-1)|I| = D|V| - D - 1,  (D-1)|I_S| <= D|V_S| - D - 1  (S induced, with an edge),
|I| = D n + 1,  |V| = (D-1) n + 2.

Structure used by the enumeration (n >= 2):
  no vertex of degree <= 1, no cut vertex  =>  G = subdivision of a skeleton S
  (2-connected loopless multigraph, min degree >= 3, cycle rank n, s = |V_S| <= 2n - 2),
  chain lengths a_e >= 1, sum_e a_e = D n + 1.
  Admissible  <=>  for every Q subset of V_S, |Q| >= 2:
      f(Q) = D|Q| - D - 1 + sum_{e in S[Q]} c(a_e) >= 0,   c(1) = 1 - D,  c(a) = min(0, a - D) (a >= 2).
Skeletons of rank n: from rank n-1 by joining two points (vertices or interior points of edges).
Isomorphic subdivisions of one skeleton differ by Aut(S) acting on edges.

Canonical certificate cert(G): individualization-refinement tree
  (refinement: colour v -> (colour v, multiset of neighbour colours) until stable;
   target cell: first non-singleton cell; individualized vertex placed first in its cell),
  cert = min over leaves of the sorted edge list under the leaf labelling;
  |Aut G| = number of leaves attaining the minimum.
"""
import itertools
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "code"))

import networkx as nx  # noqa: E402
from htk import catalog  # noqa: E402


# ---------------------------------------------------------------------- canonical form

def _refine(cell, adj):
    ncell = max(cell) + 1
    while True:
        sig = [(cell[v], tuple(sorted(cell[u] for u in adj[v]))) for v in range(len(cell))]
        keys = sorted(set(sig))
        if len(keys) == ncell:
            return cell
        rank = {k: i for i, k in enumerate(keys)}
        cell = [rank[s] for s in sig]
        ncell = len(keys)


def canon(nv, edges, all_leaves=False):
    """(cert, lab, aut[, leaves]): cert = canonical sorted edge list, lab[v] = canonical label of v,
    aut = |Aut|, leaves = all labellings attaining cert (all_leaves=True)."""
    adj = [[] for _ in range(nv)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    best, lab, count, leaves = None, None, 0, []
    stack = [_refine([0] * nv, adj)]
    while stack:
        cell = stack.pop()
        if max(cell) == nv - 1:
            cert = tuple(sorted((min(cell[a], cell[b]), max(cell[a], cell[b])) for a, b in edges))
            if best is None or cert < best:
                best, lab, count = cert, cell, 1
                leaves = [cell]
            elif cert == best:
                count += 1
                if all_leaves:
                    leaves.append(cell)
            continue
        sizes = Counter(cell)
        t = min(c for c, k in sizes.items() if k > 1)
        for v in range(nv):
            if cell[v] == t:
                key = [(c, 0 if w == v else 1) for w, c in enumerate(cell)]
                ranks = {k: i for i, k in enumerate(sorted(set(key)))}
                stack.append(_refine([ranks[k] for k in key], adj))
    if all_leaves:
        return best, lab, count, leaves
    return best, lab, count


# ---------------------------------------------------------------------- skeletons

def _multi_canon(s, medges, all_leaves=False):
    """Canonical form of a loopless multigraph via its vertex-edge incidence graph."""
    inc = []
    for i, (a, b) in enumerate(medges):
        inc.append((a, s + i))
        inc.append((b, s + i))
    return canon(s + len(medges), inc, all_leaves)


def _suppress_ok(s, medges):
    deg = [0] * s
    for a, b in medges:
        deg[a] += 1
        deg[b] += 1
    return min(deg) >= 3


def _children(s, medges):
    m = len(medges)
    out = []
    for v, w in itertools.combinations(range(s), 2):
        out.append((s, medges + [(v, w)]))
    for v in range(s):
        for e in range(m):
            a, b = medges[e]
            x = s
            new = [ed for i, ed in enumerate(medges) if i != e] + [(a, x), (x, b), (v, x)]
            out.append((s + 1, new))
    for e, f in itertools.combinations(range(m), 2):
        (a, b), (c, d) = medges[e], medges[f]
        x, y = s, s + 1
        new = [ed for i, ed in enumerate(medges) if i not in (e, f)] + [(a, x), (x, b), (c, y), (y, d), (x, y)]
        out.append((s + 2, new))
    for e in range(m):
        a, b = medges[e]
        x, y = s, s + 1
        new = [ed for i, ed in enumerate(medges) if i != e] + [(a, x), (x, y), (y, b), (x, y)]
        out.append((s + 2, new))
    return out


@lru_cache(maxsize=None)
def skeletons(n, smax=None):
    """Skeletons of cycle rank n (>= 2) with at most smax vertices: tuple of (s, edges, edge_perms),
    edge_perms = Aut(S) acting on edge positions (tuple of tuples)."""
    if smax is None:
        smax = 2 * n - 2
    if n == 2:
        base = [(2, [(0, 1), (0, 1), (0, 1)])]
    else:
        base = []
        for s0, e0, _ in skeletons(n - 1, smax):
            base.extend(c for c in _children(s0, list(e0)) if c[0] <= smax)
    seen = {}
    for s, medges in base:
        if s > smax or not _suppress_ok(s, medges):
            continue
        cert, lab, aut = _multi_canon(s, medges)
        key = (s, cert)
        if key not in seen:
            seen[key] = (s, medges)
    out = []
    for key in sorted(seen):
        s, medges = seen[key]
        cert, lab, aut, leaves = _multi_canon(s, medges, all_leaves=True)
        m = len(medges)
        # leaf labelling L maps vertex/edge-node -> canonical position; automorphisms L0^-1 L
        inv0 = {c: i for i, c in enumerate(leaves[0])}
        perms = set()
        for L in leaves:
            perm = tuple(inv0[L[s + e]] - s for e in range(m))
            perms.add(perm)
        assert aut % len(perms) == 0
        out.append((s, tuple(medges), tuple(sorted(perms))))
    return tuple(out)


# ---------------------------------------------------------------------- subdivisions

def _compositions(total, parts, amax):
    """All compositions of total into parts entries in [1, amax], as an int array."""
    rows = []

    def rec(prefix, left, k):
        if k == 1:
            if 1 <= left <= amax:
                rows.append(prefix + [left])
            return
        lo = max(1, left - amax * (k - 1))
        hi = min(amax, left - (k - 1))
        for a in range(lo, hi + 1):
            rec(prefix + [a], left - a, k - 1)

    rec([], total, parts)
    return np.array(rows, dtype=np.int64).reshape(-1, parts)


def subdivide(s, medges, lengths):
    """Simple graph from skeleton and chain lengths: (nv, edges, chains), chains[i] = vertex path."""
    nv = s
    edges, chains = [], []
    for (a, b), L in zip(medges, lengths):
        path = [a]
        for _ in range(int(L) - 1):
            path.append(nv)
            nv += 1
        path.append(b)
        chains.append(path)
        edges.extend(zip(path, path[1:]))
    return nv, edges, chains


def admissible_subdivisions(D, n, s, medges, perms):
    """Orbit representatives (under Aut S) of admissible simple subdivisions: list of length tuples."""
    m = len(medges)
    N = D * n + 1
    A = _compositions(N, m, D)
    if len(A) == 0:
        return []
    # simplicity: parallel skeleton edges not both of length 1
    groups = {}
    for i, (a, b) in enumerate(medges):
        groups.setdefault((min(a, b), max(a, b)), []).append(i)
    ok = np.ones(len(A), dtype=bool)
    for idx in groups.values():
        if len(idx) > 1:
            ok &= (A[:, idx] == 1).sum(axis=1) <= 1
    A = A[ok]
    if len(A) == 0:
        return []
    # admissibility on branch subsets
    C = np.where(A == 1, 1 - D, np.minimum(0, A - D))
    for q in range(2, s + 1):
        for Q in itertools.combinations(range(s), q):
            Qs = set(Q)
            inside = [i for i, (a, b) in enumerate(medges) if a in Qs and b in Qs]
            if not inside:
                continue
            f = D * q - D - 1 + C[:, inside].sum(axis=1)
            keep = f >= 0
            A, C = A[keep], C[keep]
            if len(A) == 0:
                return []
    # orbit representatives: lexicographically minimal under edge permutations
    base = D + 1
    weights = np.array([base ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    key = A @ weights
    keep = np.ones(len(A), dtype=bool)
    for perm in perms:
        key2 = A[:, list(perm)] @ weights
        keep &= key <= key2
    return [tuple(int(x) for x in row) for row in A[keep]]


def enumerate_admissible(D, n):
    """List of records: dict(nv, edges (canonical), aut, skel (s, medges, lengths), chains)."""
    if n == 1:
        nv = D + 1
        edges = [(i, (i + 1) % nv) for i in range(nv)]
        cert, lab, aut = canon(nv, edges)
        return [dict(nv=nv, edges=cert, aut=aut, skeleton=None)]
    out = []
    smax = min(2 * n - 2, (D - 1) * n + 2)
    for s, medges, perms in skeletons(n, smax):
        for lengths in admissible_subdivisions(D, n, s, medges, perms):
            nv, edges, chains = subdivide(s, medges, lengths)
            cert, lab, aut = canon(nv, edges)
            skel = sorted((min(lab[a], lab[b]), max(lab[a], lab[b]), L) for (a, b), L in zip(medges, lengths))
            out.append(dict(nv=nv, edges=cert, aut=aut, skeleton=skel))
    out.sort(key=lambda r: r["edges"])
    certs = [r["edges"] for r in out]
    assert len(set(certs)) == len(certs), "duplicate certificates"
    return out


def henneberg_extensions(nv, edges):
    """D = 2: Henneberg I and II extensions of a Laman graph (new vertex nv)."""
    E = [tuple(e) for e in edges]
    Es = set(E)
    out = []
    x = nv
    for a, b in itertools.combinations(range(nv), 2):
        out.append(E + [(a, x), (b, x)])
    for i, (a, b) in enumerate(E):
        rest = E[:i] + E[i + 1:]
        for c in range(nv):
            if c != a and c != b:
                out.append(rest + [(a, x), (b, x), (c, x)])
    return out


# ---------------------------------------------------------------------- flags

def to_nx(nv, edges):
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    return G


def _key(G):
    nodes = list(G.nodes())
    idx = {v: i for i, v in enumerate(nodes)}
    cert, _, _ = canon(len(nodes), [(idx[a], idx[b]) for a, b in G.edges()])
    return len(nodes), cert


class Reducer:
    """Memoized versions of htk.catalog.chain_reducible and yd_reducible (same moves, same order)."""

    def __init__(self):
        self.ch = {}
        self.yd = {}

    def chain_reducible(self, G, d):
        if G.number_of_nodes() == 2:
            return True
        k = (d, _key(G))
        if k in self.ch:
            return self.ch[k]
        res = False
        for p, q in itertools.combinations(list(G.nodes()), 2):
            ch = catalog.chains_between(G, p, q)
            for kk in range(2, len(ch) + 1):
                for sub in itertools.combinations(ch, kk):
                    if sum(len(x) + 1 for x in sub) != d * (kk - 1) + 1:
                        continue
                    H = G.copy()
                    H.remove_nodes_from(v for x in sub for v in x)
                    H.add_edge(p, q)
                    if self.chain_reducible(H, d):
                        res = True
                        break
                if res:
                    break
            if res:
                break
        self.ch[k] = res
        return res

    def yd_reducible(self, G):
        if G.number_of_nodes() == 2:
            return True
        k = _key(G)
        if k in self.yd:
            return self.yd[k]
        res = False
        for v in list(G.nodes()):
            nb = list(G.neighbors(v))
            if len(nb) == 2 and G.has_edge(*nb):
                H = G.copy()
                H.remove_node(v)
                if catalog.tight_ok(H, 2) and self.yd_reducible(H):
                    res = True
                    break
            if len(nb) == 3:
                pairs = list(itertools.combinations(nb, 2))
                present = [p for p in pairs if G.has_edge(*p)]
                if len(present) == 2:
                    H = G.copy()
                    H.remove_node(v)
                    H.add_edge(*next(p for p in pairs if not G.has_edge(*p)))
                    if catalog.tight_ok(H, 2) and self.yd_reducible(H):
                        res = True
                        break
        self.yd[k] = res
        return res


def branch_check(D, nv, edges):
    """Independent admissibility test: htk.bulk_kernels._check_admissible (chain subsets)."""
    from htk.graph import Graph
    from htk.bulk_kernels import _check_admissible
    try:
        return _check_admissible(Graph(nv, edges), D)
    except ValueError:
        return False
