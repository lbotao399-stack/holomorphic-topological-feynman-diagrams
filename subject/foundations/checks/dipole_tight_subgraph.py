"""Run from the repository root: PYTHONPATH=code python3 subject/foundations/checks/dipole_tight_subgraph.py
H=1,T=1, n=4: non-adjacent dipole zeros vs (H1) p,q in a common tight subgraph |I_S|=2|V_S|-3,
(H3) Gamma+pq has a subgraph with |I_S|>2|V_S|-3 containing the new edge (pq dependent in the 2d rigidity matroid)."""
import itertools, random
from fractions import Fraction as Fr
from htk import catalog, brute
rng = random.Random(3)
def tight_sub(edges, nv, p, q):
    for k in range(3, nv):
        for S in itertools.combinations(range(nv), k):
            if p in S and q in S:
                m = sum(1 for a, b in edges if a in S and b in S)
                if m == 2 * k - 3: return True
    return False
tab = {}
for G in catalog.tight_graphs(2, 4):
    adj = {frozenset(e) for e in G.edges}
    for p, q in itertools.combinations(range(G.nv), 2):
        if frozenset((p, q)) in adj: continue
        lam = [[Fr(0)] for _ in range(G.nv)]; lam[p] = [Fr(1)]; lam[q] = [Fr(-1)]
        z = all(brute.density(G, [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(G.ne)], lam, T=1).coeff == 0 for _ in range(3))
        key = (tight_sub(G.edges, G.nv, p, q), z); tab[key] = tab.get(key, 0) + 1
print("n=4: (p,q in a proper tight subgraph, D=0) -> count:", dict(sorted(tab.items())))
