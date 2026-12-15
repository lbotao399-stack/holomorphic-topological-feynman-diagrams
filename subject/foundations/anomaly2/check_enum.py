"""Check (a): brute-force enumeration of G_{H,0}(2), H = 1..5, against Theorem A (thetas, l3 <= H).

Every connected multigraph with |V| = 2H, |I| = 2H+1 (no self-loops) = spanning tree + 2 edges:
unlabelled trees (networkx.nonisomorphic_trees) x multisets of 2 vertex pairs.  Own admissibility
test: Definition def:admissible on every vertex subset S with I_S nonempty,
(H-1)|I_S| <= H|S| - H - 1.  Independent test (H >= 2): pebble game, evaluate.sparsity_tight.
Isomorphism classes: networkx MultiGraph isomorphism.  Theta type: branch vertices of degree 3,
path lengths between them.  Count: Alcuin numbers round((H+2)^2/12) checked for H <= 40 against
the finite sum of Theorem A.
"""
import sys
import os
import time
from itertools import combinations_with_replacement
import numpy as np
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'code'))
sys.path.insert(0, os.path.join(REPO, 'subject', 'evaluator'))
sys.path.insert(0, HERE)
from theta_lib import thetas  # noqa: E402
from htk.graph import Graph  # noqa: E402
from evaluate import sparsity_tight  # noqa: E402


def trees(nv):
    if nv == 2:
        return [nx.Graph([(0, 1)])]
    return list(nx.nonisomorphic_trees(nv))


def theta_type(G):
    """Sorted path lengths if G is a theta multigraph (two vertices of degree 3, the others of degree 2)."""
    deg = dict(G.degree())
    br = [v for v, d in deg.items() if d == 3]
    if len(br) != 2 or any(d not in (2, 3) for d in deg.values()):
        return None
    a, b = br
    lengths = [1] * G.number_of_edges(a, b)
    rest = G.copy()
    rest.remove_nodes_from(br)
    for comp in nx.connected_components(rest):
        lengths.append(len(comp) + 1)
    return tuple(sorted(lengths)) if len(lengths) == 3 else None


def invariant(G):
    deg = dict(G.degree())
    mult = sorted((min(deg[u], deg[v]), max(deg[u], deg[v]), G.number_of_edges(u, v))
                  for u, v in set(tuple(sorted(e)) for e in G.edges()))
    return (tuple(sorted(deg.values())), tuple(mult))


def main():
    t0 = time.time()
    allok = True
    for H in range(1, 6):
        nv, ne = 2 * H, 2 * H + 1
        pairs = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
        pidx = {p: k for k, p in enumerate(pairs)}
        subsets = np.arange(1 << nv)
        size = np.array([bin(s).count('1') for s in range(1 << nv)])
        inside = np.zeros((len(pairs), 1 << nv), dtype=np.int16)
        for k, (i, j) in enumerate(pairs):
            inside[k] = ((subsets >> i) & 1) & ((subsets >> j) & 1)
        bound = H * size - H - 1
        n_graphs, n_adm = 0, 0
        reps = {}
        for T in trees(nv):
            tidx = [pidx[tuple(sorted(e))] for e in T.edges()]
            for extra in combinations_with_replacement(range(len(pairs)), 2):
                idx = tidx + list(extra)
                n_graphs += 1
                cnt = inside[idx].sum(axis=0)
                own = bool(np.all((cnt == 0) | ((H - 1) * cnt <= bound)))
                n_adm += own
                G = nx.MultiGraph()
                G.add_nodes_from(range(nv))
                G.add_edges_from(pairs[k] for k in idx)
                bucket = reps.setdefault(invariant(G), [])
                hit = next((r for r in bucket if nx.is_isomorphic(G, r[0])), None)
                if hit is None:
                    bucket.append([G, own, [pairs[k] for k in idx]])
                elif hit[1] != own:
                    raise RuntimeError("admissibility not an isomorphism invariant")
        classes_all = [r for b in reps.values() for r in b]
        classes = [(None, r[0]) for r in classes_all if r[1]]
        pebble_agree = 0
        for G, own, edl in classes_all:
            if H >= 2:
                pebble_agree += (sparsity_tight(Graph(nv, edl), H) == own)
        found = sorted(theta_type(G) for _, G in classes)
        expect = thetas(H)
        nonadm_classes = sum(1 for r in classes_all if not r[1])
        ok = (found == expect) and (H == 1 or pebble_agree == len(classes_all))
        allok &= ok
        print("H=%d |V|=%d |I|=%d: labelled tree+2 candidates %d; iso classes of connected 2-loop multigraphs %d "
              "(admissible %d, not admissible %d)" % (H, nv, ne, n_graphs, len(classes_all), len(classes), nonadm_classes))
        print("      admissible labelled candidates %d; admissible classes = %s ; Theorem A = %s ; pebble game = own test on %s/%d classes ; %s"
              % (n_adm, found, expect, pebble_agree if H >= 2 else 'n/a', len(classes_all), 'OK' if ok else 'FAIL'))
    # Alcuin count
    cnt_ok = True
    for H in range(1, 41):
        s = sum(c + 1 - (-(-(2 * H + 1 - c) // 2)) for c in range(-(-(2 * H + 1) // 3), H + 1))
        cnt_ok &= (len(thetas(H)) == s == (H + 2) ** 2 // 12 + (1 if ((H + 2) ** 2) % 12 >= 6 else 0))
    print("count |G_{H,0}(2)| = sum_c (c+1-ceil((2H+1-c)/2)) = round((H+2)^2/12), H<=40:", cnt_ok)
    from fractions import Fraction as Fr
    pf_ok = True
    for H in range(1, 41):
        N = H - 1
        parts = sum(1 for a in range(N + 1) for b in range(a + 1) for c in range(b + 1) if a + b + c == N)
        exact = Fr((N + 3) ** 2, 12) - Fr(7, 72) + Fr((-1) ** N, 8) + Fr(2, 9) * (1 if N % 3 == 0 else Fr(-1, 2))
        pf_ok &= (parts == exact == len(thetas(H)))
    print("|G_{H,0}(2)| = p_{<=3}(H-1) = (H+2)^2/12 - 7/72 + (-1)^(H-1)/8 + (2/9)c_3(H-1), H<=40:", pf_ok)
    cnt_ok &= pf_ok
    print("counts H=1..12:", [len(thetas(H)) for H in range(1, 13)])
    print("RESULT check_enum: %s  (%.1f s)" % ('PASS' if allok and cnt_ok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
