"""Independent brute-force enumeration of R_n from the definitions:
G = tree T on N=2n+1 vertices + root r joined to n+1 marked vertices (single spokes),
I-vertex valence <= 3, and 2|E_S| <= 3|S|-4 for EVERY vertex subset S (|S|>=2) of G.
Counts rooted iso classes and sum 1/|Aut(G,r)|.  No use of the authors' code."""
import sys, itertools, time
from fractions import Fraction
import numpy as np
import networkx as nx
from networkx.algorithms import isomorphism as iso

def run(n):
    N = 2*n+1; r = N
    nbits = N+1
    masks = np.arange(1 << nbits, dtype=np.int64)
    pop = np.array([bin(m).count('1') for m in range(1 << nbits)])
    bound = 3*pop - 4
    big = pop >= 2
    classes = {}
    ncand = 0
    for T in nx.nonisomorphic_trees(N):
        deg = dict(T.degree())
        for M in itertools.combinations(range(N), n+1):
            Ms = set(M)
            if any(deg[v] + (v in Ms) > 3 for v in range(N)):
                continue
            ncand += 1
            edges = list(T.edges()) + [(v, r) for v in M]
            cnt = np.zeros(1 << nbits, dtype=np.int64)
            for a, b in edges:
                cnt += ((masks >> a) & 1) & ((masks >> b) & 1)
            if np.any(big & (2*cnt > bound)):
                continue
            G = nx.Graph(); G.add_nodes_from(range(N+1)); G.add_edges_from(edges)
            for v in G: G.nodes[v]['r'] = int(v == r)
            h = nx.weisfeiler_lehman_graph_hash(G, node_attr='r', iterations=5)
            bucket = classes.setdefault(h, [])
            nm = iso.categorical_node_match('r', 0)
            if not any(nx.is_isomorphic(G, H, node_match=nm) for H in bucket):
                bucket.append(G)
    reps = [G for b in classes.values() for G in b]
    nm = iso.categorical_node_match('r', 0)
    s = Fraction(0)
    for G in reps:
        aut = sum(1 for _ in iso.GraphMatcher(G, G, node_match=nm).isomorphisms_iter())
        s += Fraction(1, aut)
        # sanity: degrees
        assert all(G.degree(v) in (2, 3) for v in range(N)), [G.degree(v) for v in range(N)]
        assert G.number_of_edges() == 3*n+1
    return len(reps), s, ncand

if __name__ == '__main__':
    for n in range(1, int(sys.argv[1])+1):
        t0 = time.time()
        k, s, c = run(n)
        print(f'n={n}: classes {k}, sum 1/|Aut| = {s}, candidates {c}, {time.time()-t0:.1f}s', flush=True)
