"""Check (a') at T=1: brute-force enumeration of G_{H,1}(2), H = 0..4 (D = H+1 = 1..5), against prop:G2T1.

Every connected multigraph with |V| = 2D, |I| = 2D+1 (no self-loops) = spanning tree + 2 edges:
unlabelled trees x multisets of 2 vertex pairs.  Own admissibility test: Definition def:admissible with
D = H+T, T = 1, on every vertex subset S with I_S nonempty: (D-1)|I_S| <= D|S| - D - 1.
Independent test (D >= 2): pebble game, evaluate.sparsity_tight(G, D).  Isomorphism classes: networkx.
Expected: thetas l1 <= l2 <= l3 <= H+1, l1+l2+l3 = 2H+3; count p_{<=3}(H) = floor((H+3)^2/12 + 1/2), H <= 40.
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
from check_enum import trees, theta_type, invariant  # noqa: E402
from htk.graph import Graph  # noqa: E402
from evaluate import sparsity_tight  # noqa: E402


def thetas_t1(H):
    D = H + 1
    return sorted((l1, l2, l3) for l3 in range(1, D + 1) for l2 in range(1, l3 + 1)
                  for l1 in [2 * D + 1 - l2 - l3] if 1 <= l1 <= l2)


def main():
    t0 = time.time()
    allok = True
    for H in range(0, 5):
        D = H + 1
        nv, ne = 2 * D, 2 * D + 1
        pairs = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
        pidx = {p: k for k, p in enumerate(pairs)}
        subsets = np.arange(1 << nv)
        size = np.array([bin(s).count('1') for s in range(1 << nv)])
        inside = np.zeros((len(pairs), 1 << nv), dtype=np.int16)
        for k, (i, j) in enumerate(pairs):
            inside[k] = ((subsets >> i) & 1) & ((subsets >> j) & 1)
        bound = D * size - D - 1
        n_graphs, n_adm = 0, 0
        reps = {}
        for Tr in trees(nv):
            tidx = [pidx[tuple(sorted(e))] for e in Tr.edges()]
            for extra in combinations_with_replacement(range(len(pairs)), 2):
                idx = tidx + list(extra)
                n_graphs += 1
                cnt = inside[idx].sum(axis=0)
                own = bool(np.all((cnt == 0) | ((D - 1) * cnt <= bound)))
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
        classes = [r[0] for r in classes_all if r[1]]
        pebble_agree = sum(sparsity_tight(Graph(nv, edl), D) == own for _, own, edl in classes_all) if D >= 2 else None
        found = sorted(theta_type(G) for G in classes)
        expect = thetas_t1(H)
        ok = (found == expect) and (D == 1 or pebble_agree == len(classes_all))
        allok &= ok
        print("H=%d T=1 D=%d |V|=%d |I|=%d: labelled tree+2 candidates %d; iso classes %d (admissible %d)"
              % (H, D, nv, ne, n_graphs, len(classes_all), len(classes)))
        print("      admissible classes = %s ; prop:G2T1 = %s ; pebble game = own test on %s/%d classes ; %s"
              % (found, expect, pebble_agree if D >= 2 else 'n/a', len(classes_all), 'OK' if ok else 'FAIL'))
    cnt_ok = True
    for H in range(0, 41):
        parts = sum(1 for a in range(H + 1) for b in range(a + 1) for c in range(b + 1) if a + b + c == H)
        cnt_ok &= (len(thetas_t1(H)) == parts == ((H + 3) ** 2 * 2 + 12) // 24)
    print("|G_{H,1}(2)| = p_{<=3}(H) = floor((H+3)^2/12 + 1/2), H<=40:", cnt_ok)
    print("counts H=0..12:", [len(thetas_t1(H)) for H in range(13)])
    print("RESULT check_enum_T1: %s  (%.1f s)" % ('PASS' if allok and cnt_ok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
