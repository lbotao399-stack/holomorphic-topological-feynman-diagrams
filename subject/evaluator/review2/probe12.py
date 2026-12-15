"""Recover the section-H D3n4 inputs (rng replay, no evaluation)."""
import json, random
import sweep, common
from sweep import rand_lam, relabel
rng = random.Random(sweep.SEED + 8)
gs = json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]
plan = [("D2n3", 9), ("D2n4", 6), ("D3n3", 6), ("D4n2", 3), ("D4n3", 3), ("D5n2", 2), ("D3n4", 2), ("D5n3", 2)]
for fam, count in plan:
    D, n = int(fam[1]), int(fam[3])
    pool = [g for g in gs if g["D"] == D and g["n"] == n and not g["sp"]]
    if not pool:
        continue
    for rep in range(count):
        g = rng.choice(pool)
        for T in ((0, 1) if n % 2 == 0 and fam != "D3n4" else (0,)):
            H = D - T
            E0 = [tuple(e) for e in g["edges"]]
            nv = g["nv"]
            perm = list(range(nv)); rng.shuffle(perm)
            R = [e for e in range(len(E0)) if rng.random() < 0.5]
            sig = list(range(len(E0))); rng.shuffle(sig)
            lam = rand_lam(rng, nv, H, lo=-6, hi=6, den=3)
            if fam == "D3n4":
                print(json.dumps({"id": g["id"], "H": H, "T": T, "E0": E0, "lam": [[str(x) for x in r] for r in lam],
                                  "perm": perm, "R": R, "sig": sig}))
