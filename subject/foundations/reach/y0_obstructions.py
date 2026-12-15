"""Obstructions for Y0REACH.md section 3: explicit graphs against simpler criteria, minimal rooted obstructions.

Rhat(W) = {G : E(C) for every component C of G} (decision procedure of y0_lib, all graphs), = R(W) on 2-connected G.
Rooted-minor steps on (G, W): delete an edge, delete a vertex, contract an edge (merged vertex in W iff an end is),
remove a vertex from W.  Minimal obstruction: (G, W) outside Rhat, every one-step rooted minor inside.

Run from the repo root under the guard:
  PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 subject/foundations/reach/y0_obstructions.py
Output: reach/y0_obstructions.log
"""
import itertools
import os
import sys
import time
from collections import Counter

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from y0_lib import (automorphisms, bits, brute_simple, decide, load_atlas, mask_of, masks,  # noqa: E402
                    orbit_reps, Reach)

LOG = open(os.path.join(HERE, "y0_obstructions.log"), "w")


def out(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rhat(nv, edges, W):
    return Reach(nv, masks(nv, edges), W).reducible()


def tw_le3(nv, edges):
    return rhat(nv, edges, 0)


def rooted_k4(nv, edges, W):
    """K4 minor with every branch set meeting W: exhaustive assignment V -> {0,1,2,3,unused}."""
    if W.bit_count() < 4:
        return False
    adj = masks(nv, edges)
    order = sorted(range(nv), key=lambda v: -adj[v].bit_count())
    cls = [0, 0, 0, 0]

    def connected(m):
        if not m:
            return False
        comp = m & -m
        fr = comp
        while fr:
            nb = 0
            for v in bits(fr):
                nb |= adj[v]
            nb &= m & ~comp
            comp |= nb
            fr = nb
        return comp == m

    def adjacent(a, b):
        for v in bits(a):
            if adj[v] & b:
                return True
        return False

    def rec(i, used):
        if i == nv:
            if used < 4:
                return False
            if not all(c & W and connected(c) for c in cls):
                return False
            return all(adjacent(cls[a], cls[b]) for a, b in itertools.combinations(range(4), 2))
        v = order[i]
        for c in range(min(used + 1, 4)):
            cls[c] |= 1 << v
            if rec(i + 1, max(used, c + 1)):
                cls[c] &= ~(1 << v)
                return True
            cls[c] &= ~(1 << v)
        return rec(i + 1, used)

    return rec(0, 0)


def kappa_augmented(nv, edges, W):
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    extra = []
    for u, v in itertools.combinations([x for x in range(nv) if (W >> x) & 1], 2):
        if not G.has_edge(u, v) and nx.node_connectivity(G, u, v) >= 3:
            extra.append((u, v))
    return extra, tw_le3(nv, list(edges) + extra)


def describe(name, nv, edges, W, k4=True):
    G = nx.Graph(edges)
    b, ns, _ = brute_simple(nv, masks(nv, edges), W)
    d, _ = decide(nv, edges, W)
    extra, aug = kappa_augmented(nv, edges, W)
    rk = rooted_k4(nv, edges, W) if k4 else None
    out("  %-34s |V|=%d |E|=%d W=%s: reach brute %s, decision %s | tw<=3 %s | W-rooted K4 minor %s | "
        "kappa>=3 pairs %s, tw(G+pairs)<=3 %s | planar %s | 2-connected %s"
        % (name, nv, len(edges), sorted(bits(W)), b, d, tw_le3(nv, edges), rk, extra, aug,
           nx.check_planarity(G)[0], nx.is_biconnected(G)))
    return d


# ------------------------------------------------------------------------------------------ minors
def one_step(nv, edges, W):
    E = sorted(set((min(u, v), max(u, v)) for u, v in edges))
    res = []
    for e in E:
        res.append((nv, [f for f in E if f != e], W, "del %s" % (e,)))
    for v in range(nv):
        mp = {x: (x if x < v else x - 1) for x in range(nv) if x != v}
        E2 = [(mp[a], mp[b]) for a, b in E if v not in (a, b)]
        W2 = mask_of(mp[x] for x in bits(W) if x != v)
        res.append((nv - 1, E2, W2, "delv %d" % v))
    for (u, v) in E:
        mp = {x: (x if x < v else x - 1) for x in range(nv) if x != v}
        mp[v] = mp[u]
        E2 = sorted(set((min(mp[a], mp[b]), max(mp[a], mp[b])) for a, b in E if mp[a] != mp[b]))
        W2 = mask_of(mp[x] for x in bits(W))
        res.append((nv - 1, E2, W2, "con %s" % ((u, v),)))
    for w in bits(W):
        res.append((nv, E, W & ~(1 << w), "unroot %d" % w))
    return res


def minimal(nv, edges, W):
    if rhat(nv, edges, W):
        return False
    return all(rhat(n2, e2, w2) for n2, e2, w2, _ in one_step(nv, edges, W))


def graph_name(G):
    named = {
        "K4": nx.complete_graph(4), "K5": nx.complete_graph(5), "K222": nx.octahedral_graph(),
        "V8": nx.circulant_graph(8, [1, 4]), "C5xK2": nx.circular_ladder_graph(5),
        "prism": nx.circular_ladder_graph(3), "K33": nx.complete_bipartite_graph(3, 3),
        "W4": nx.wheel_graph(5), "W5": nx.wheel_graph(6), "cube": nx.hypercube_graph(3),
    }
    G5e = nx.complete_graph(5)
    G5e.remove_edge(0, 1)
    named["K5-e"] = G5e
    for nm, H in named.items():
        if nx.is_isomorphic(G, H):
            return nm
        for e in list(H.edges()):
            H2 = H.copy()
            H2.remove_edge(*e)
            if nx.is_isomorphic(G, H2):
                return "%s-e" % nm
    return "-"


def search_small(maxn=7):
    out("== minimal rooted obstructions, connected graphs with |V| <= %d (networkx graph atlas), every W" % maxn)
    t0 = time.time()
    found = []
    tested = Counter()
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n == 0 or n > maxn or not nx.is_connected(G):
            continue
        G = nx.convert_node_labels_to_integers(G)
        E = [tuple(e) for e in G.edges()]
        auts = automorphisms(n, E)
        reps = orbit_reps(n, list(range(1 << n)), auts)
        tested["graphs"] += 1
        for W in reps:
            tested["pairs"] += 1
            if minimal(n, E, W):
                found.append((n, E, W))
    out("  connected graphs %d, (G, W) orbits %d, minimal obstructions %d  [%.1fs]"
        % (tested["graphs"], tested["pairs"], len(found), time.time() - t0))
    for n, E, W in found:
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(E)
        degW = sorted(G.degree(w) for w in bits(W))
        out("  |V|=%d |E|=%d %-8s |W|=%d W=%s deg(W)=%s degrees=%s 2-conn %s planar %s tw<=3 %s graph6 %s"
            % (n, len(E), graph_name(G), W.bit_count(), sorted(bits(W)), degW,
               sorted((d for _, d in G.degree()), reverse=True), nx.is_biconnected(G), nx.check_planarity(G)[0],
               tw_le3(n, E), nx.to_graph6_bytes(G, header=False).decode().strip()))
        out("      edges %s" % " ".join("%d%d" % e for e in sorted(E)))
    return found


def deltawye(G0, maxv):
    """BFS over simple graphs up to isomorphism (P eager) with S (degree 2), Y->Delta (degree 3, no source
    condition) and Delta->Y (triangle -> new vertex), |V| <= maxv; returns a move list reaching 2 vertices."""
    from collections import deque

    def moves(G):
        for v in list(G.nodes()):
            d = G.degree(v)
            if d in (2, 3) and G.number_of_nodes() >= 3:
                H = G.copy()
                nb = list(H.neighbors(v))
                H.remove_node(v)
                H.add_edges_from(itertools.combinations(nb, 2))
                yield ("S" if d == 2 else "Y->D", v), H
        if G.number_of_nodes() < maxv:
            for tri in [c for c in nx.enumerate_all_cliques(G) if len(c) == 3]:
                H = G.copy()
                H.remove_edges_from(itertools.combinations(tri, 2))
                x = max(G.nodes()) + 1
                H.add_edges_from((x, u) for u in tri)
                yield ("D->Y", tuple(tri)), H

    G0 = nx.convert_node_labels_to_integers(G0)
    buckets = {}

    def find(G):
        h = nx.weisfeiler_lehman_graph_hash(G)
        for i, H in enumerate(buckets.get(h, [])):
            if nx.is_isomorphic(G, H):
                return (h, i), False
        buckets.setdefault(h, []).append(G)
        return (h, len(buckets[h]) - 1), True

    k0, _ = find(G0)
    parent = {k0: None}
    q = deque([(k0, G0)])
    while q:
        k, G = q.popleft()
        if G.number_of_nodes() == 2:
            path = []
            while parent[k] is not None:
                k, mv = parent[k]
                path.append(mv)
            return path[::-1], len(parent)
        for mv, H in moves(G):
            H = nx.convert_node_labels_to_integers(H)
            k2, new = find(H)
            if new:
                parent[k2] = (k, mv)
                q.append((k2, H))
    return None, len(parent)


def main():
    t0 = time.time()
    out("== explicit graphs")
    K4 = list(itertools.combinations(range(4), 2))
    describe("K4, W = V", 4, K4, 0b1111)
    describe("K4, W = 3 vertices", 4, K4, 0b0111)
    K5e = [e for e in itertools.combinations(range(5), 2) if e != (3, 4)]
    describe("K5-e (missing 34), W = {3,4}", 5, K5e, 0b11000)
    describe("K5-e, W = {0,3} (deg 4, deg 3)", 5, K5e, 0b01001)
    describe("K5-e, W = {0,1,2}", 5, K5e, 0b00111)
    Gv = K5e + [(5, 4), (5, 0)]
    describe("K5-e + 5~{0,4}, W = {3,5}", 6, Gv, (1 << 3) | (1 << 5))
    describe("K5-e + 5~{0,4}, W = {3,4}", 6, Gv, (1 << 3) | (1 << 4))
    oct_ = [tuple(e) for e in nx.octahedral_graph().edges()]
    describe("octahedron K222, W = 0", 6, oct_, 0)
    V8 = [tuple(e) for e in nx.circulant_graph(8, [1, 4]).edges()]
    describe("Wagner V8, W = 0", 8, V8, 0)
    P5 = [tuple(e) for e in nx.convert_node_labels_to_integers(nx.circular_ladder_graph(5)).edges()]
    describe("pentagonal prism C5xK2, W = 0", 10, P5, 0, k4=False)
    for nm, H in (("octahedron", nx.octahedral_graph()), ("pentagonal prism", nx.circular_ladder_graph(5))):
        path, ns = deltawye(H, H.number_of_nodes() + 2)
        out("  %s: S, P, Y->Delta, Delta->Y (|V| <= %d) reach B_2: %s, %d moves %s (%d isomorphism classes)"
            % (nm, H.number_of_nodes() + 2, path is not None, len(path or []), path, ns))
    K5 = list(itertools.combinations(range(5), 2))
    describe("K5, W = 0", 5, K5, 0)
    K33 = [(a, b) for a in range(3) for b in range(3, 6)]
    for W in (0b000011, 0b001001, 0b000111, 0b001011, 0b111111):
        describe("K33, W = %s" % sorted(bits(W)), 6, K33, W)

    out("== minimality of the four treewidth-4 graphs (W = 0) and of H - e, W = ends of e")
    for nm, nv, E in (("K5", 5, K5), ("K222", 6, oct_), ("V8", 8, V8), ("C5xK2", 10, P5)):
        out("  %-6s W=0 minimal %s" % (nm, minimal(nv, E, 0)))
        auts = automorphisms(nv, E)
        seen = set()
        for e in E:
            key = min(tuple(sorted((p[e[0]], p[e[1]]))) for p in auts)
            if key in seen:
                continue
            seen.add(key)
            E2 = [f for f in E if f != e]
            W = (1 << e[0]) | (1 << e[1])
            G2 = nx.Graph(E2)
            out("  %-6s - %s, W = ends: in R %s, minimal %s, kappa(ends) %d, tw(H-e)<=3 %s"
                % (nm, e, rhat(nv, E2, W), minimal(nv, E2, W), nx.node_connectivity(G2, e[0], e[1]),
                   tw_le3(nv, E2)))

    out("== K4 subdivisions at (D, n) = (3, 3), W = bivalent vertices (four marks)")
    A = load_atlas()
    for g in A["graphs"]:
        if (g["D"], g["n"]) == (3, 3) and not g["sp"]:
            nv, E = g["nv"], [tuple(e) for e in g["edges"]]
            adj = masks(nv, E)
            biv = mask_of(v for v in range(nv) if adj[v].bit_count() == 2)
            describe("%s chains %s" % (g["id"], sorted(c[2] for c in g["chains"])), nv, E, biv)

    search_small(7)
    out("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
