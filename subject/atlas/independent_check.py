"""Run in subject/atlas: python3 independent_check.py graphs.json  (needs networkx)
Independent check of subject/atlas/graphs.json: global count, subgraph bound (nv<=9),
ID uniqueness, pairwise non-isomorphism within (D,n) classes of size <= 300 (networkx)."""
import json, itertools, collections, sys
import networkx as nx
d = json.load(open(sys.argv[1]))
gs = d['graphs']
bad = 0
for g in gs:
    D, n, nv, E = g['D'], g['n'], g['nv'], [tuple(e) for e in g['edges']]
    ok = len(E) == D*n+1 and nv == (D-1)*n+2 and (D-1)*len(E) == D*nv-D-1
    if ok and nv <= 9:
        for k in range(2, nv):
            for S in itertools.combinations(range(nv), k):
                s = set(S); m = sum(1 for a, b in E if a in s and b in s)
                if m and (D-1)*m > D*k-D-1: ok = False; break
            if not ok: break
    bad += not ok
print("graphs", len(gs), "count/subgraph-bound violations", bad, "(subgraph bound tested for nv<=9)")
print("ids unique", len({g['id'] for g in gs}) == len(gs))
byc = collections.defaultdict(list)
for g in gs: byc[(g['D'], g['n'])].append(g)
for (D, n), L in sorted(byc.items()):
    if len(L) > 300: print(f"D={D} n={n}: {len(L)} graphs, isomorphism test skipped"); continue
    Gs = []
    for g in L:
        M = nx.MultiGraph(); M.add_nodes_from(range(g['nv'])); M.add_edges_from(tuple(e) for e in g['edges']); Gs.append(M)
    iso = sum(1 for i, j in itertools.combinations(range(len(Gs)), 2) if nx.is_isomorphic(Gs[i], Gs[j]))
    print(f"D={D} n={n}: {len(L)} graphs, isomorphic pairs {iso}", flush=True)
# large classes: bucket by Weisfeiler-Lehman hash, isomorphism inside buckets (admissible graphs are simple)
for (D, n), L in sorted(byc.items()):
    if len(L) <= 300: continue
    buckets = collections.defaultdict(list)
    for g in L:
        G = nx.Graph(); G.add_nodes_from(range(g['nv'])); G.add_edges_from(tuple(e) for e in g['edges'])
        buckets[nx.weisfeiler_lehman_graph_hash(G, iterations=4)].append(G)
    iso = sum(1 for B in buckets.values() for i, j in itertools.combinations(range(len(B)), 2) if nx.is_isomorphic(B[i], B[j]))
    print(f"D={D} n={n}: {len(L)} graphs, {len(buckets)} WL buckets, isomorphic pairs {iso}", flush=True)
