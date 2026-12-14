"""Run from the repository root: PYTHONPATH=code python3 subject/foundations/checks/edge_dipole.py
T=1: first holomorphic source component a dipole across an edge, other components random balanced
=> D_Gamma(t)=0 (claim). Control: dipole on a non-adjacent pair."""
import itertools, random, sys, time
from fractions import Fraction as Fr
from htk import catalog, brute
rng = random.Random(11)
def run(H, n, maxg=None):
    D = H + 1
    gs = catalog.tight_graphs(D, n)
    if maxg: gs = gs[:maxg]
    te = ze = tn = zn = 0
    for G in gs:
        adj = {frozenset(e) for e in G.edges}
        for (p, q) in itertools.combinations(range(G.nv), 2):
            vals = []
            for _ in range(2):
                lam = [[Fr(0)] * H for _ in range(G.nv)]
                lam[p][0] = Fr(1); lam[q][0] = Fr(-1)
                for i in range(1, H):
                    col = [Fr(rng.randint(-9, 9)) for _ in range(G.nv - 1)]
                    col.append(-sum(col))
                    for v in range(G.nv): lam[v][i] = col[v]
                t = [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(G.ne)]
                vals.append(brute.density(G, t, lam, T=1).coeff)
            z = all(v == 0 for v in vals)
            if frozenset((p, q)) in adj: te += 1; ze += z
            else: tn += 1; zn += z
    print(f"(H,T)=({H},1) n={n}: {len(gs)} graphs; edge dipole D=0: {ze}/{te}; non-adjacent pair D=0: {zn}/{tn}", flush=True)
t0 = time.time()
run(1, 2); run(2, 2); run(3, 2); run(1, 4)
print("seconds", round(time.time() - t0, 1))
