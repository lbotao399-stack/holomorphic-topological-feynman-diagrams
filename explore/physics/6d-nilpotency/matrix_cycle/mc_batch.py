"""Random matrix-cycle functionals for (Q^2)_{hbar^5}, mod p, until a wall-clock budget is used.
Usage: python mc_batch.py SEED BUDGET_SECONDS OUT.jsonl [--maxb k]"""
import json, random, sys, time
from argparse import ArgumentParser
from itertools import permutations

from mc_general import graph_sum, P

ap = ArgumentParser()
ap.add_argument("seed", type=int)
ap.add_argument("budget", type=float)
ap.add_argument("out")
ap.add_argument("--minb", type=int, default=4, help="minimal number of d/s boundaries")
ap.add_argument("--count", type=int, default=10**9)
ap.add_argument("--maxb", type=int, default=14)
a = ap.parse_args()
n = 5
rng = random.Random(a.seed)
words = sorted(set(permutations(("g1", "g2", "b", "b", "b", "b"))))
t0 = time.time()
k = 0
last = 0
while k < a.count and time.time() - t0 + 1.5 * last < a.budget:
    while True:
        pos = [0] + sorted(rng.sample(range(1, 14), 5))
        pattern = "".join("d" if i in pos else "s" for i in range(14))
        nb = sum(pattern[i] != pattern[(i + 1) % 14] for i in range(14))
        if a.minb <= nb <= a.maxb:
            break
    types = rng.choice(words)
    mom = tuple(tuple(rng.randint(-9, 9) for _ in range(3)) for _ in range(n + 3))
    t1 = time.time()
    rows = graph_sum(n, pattern, types, mom)
    p = P()
    tot = sum(v for _, _, v in rows.values()) % p
    nz = {s: v for s, (_, _, v) in rows.items() if v}
    rec = dict(seed=a.seed, index=k, pattern=pattern, boundaries=nb, types=types, momenta=mom, P=p,
               residual=tot, nonzero=nz, with_histories=sum(1 for c, _, _ in rows.values() if c),
               seconds=round(time.time() - t1, 1))
    with open(a.out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    last = time.time() - t1
    print(k, pattern, nb, ",".join(types), "nonzero", len(nz), "residual", tot, "%.0fs" % last, flush=True)
    k += 1
print("done", k, "functionals, %.0fs" % (time.time() - t0))
