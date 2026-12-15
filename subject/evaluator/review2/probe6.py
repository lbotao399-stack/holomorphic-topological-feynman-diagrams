"""Find the section-D D3n4 (2,1) input that exceeded 2 GB, and locate the allocation."""
import faulthandler, random, sys, time
import sweep
from sweep import admissible_graph, rand_lam, graph, is_sp
from fractions import Fraction as F
rng = random.Random(sweep.SEED + 4)
for D, n, big in [(2, 2, False), (2, 2, True), (3, 2, False), (3, 2, True), (4, 2, True), (2, 4, False), (2, 4, True), (3, 4, False)]:
    H = D - 1
    for rep in range(3 if n == 2 else 2):
        E = admissible_graph(rng, D, n)
        G = graph(E)
        if big:
            lam = [[F(rng.randint(-10 ** 6, 10 ** 6), rng.randint(1, 10 ** 3)) for _ in range(H)] for _ in range(G.nv - 1)]
        else:
            lam = rand_lam(rng, G.nv, H)
        if (D, n) == (3, 4):
            print("E =", E, "sp =", is_sp(G, D))
            print("lam =", [[str(x) for x in r] for r in lam])
            sys.exit(0)
