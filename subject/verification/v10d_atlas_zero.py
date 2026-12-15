"""v10d: s09 prop:A8atlas (Atlas zero sets). T=1, kappa=0; atlas graphs (H,T)=(1,1) n=2,4; (2,1), (3,1) n=2.
For every W in V, |W|>=2: lambda^1 random rational supported on W (sum 0), lambda^{i>=2} random; exact W-form
(v10_lib.KForm, R = (-1)^{n/2} Pf(A)), two random rational t (third draw before declaring a predicted-nonzero support zero).
rigid: W in V(S), S proper connected edge set with |S| = D l(S)+1;  series: W in V(K), K connected in a series class Q
(non-bridge edges with C columns equal up to sign).  Orbits under Aut(Gamma) (brute-force permutations).
atlas/graphs.json read as data.  Run: python3 v10d_atlas_zero.py"""
import itertools
import json
import os
import random
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v10_lib as L  # noqa: E402

T0 = time.time()
rng = random.Random(20261214 + 4)
NFAIL = 0


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


def generic(nv, supp=None):
    supp = list(range(nv)) if supp is None else sorted(supp)
    v = [Fr(0)] * nv
    x = [Fr(rng.randint(-50, 50), rng.randint(1, 7)) for _ in supp]
    x[-1] -= sum(x)
    for c, val in zip(supp, x):
        v[c] = val
    return v


def automorphisms(nv, ed):
    target = Counter(frozenset(e) for e in ed)
    out = []
    for p in itertools.permutations(range(nv)):
        if Counter(frozenset((p[a], p[b])) for a, b in ed) == target:
            out.append(p)
    return out


ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]
sel = [g for g in ATL if (g["D"], g["n"]) in ((2, 2), (2, 4), (3, 2), (4, 2))]
tot = Counter()
for g in sel:
    nv, ed, D = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
    H, N = D - 1, len(ed)
    pts = [L.KForm(nv, ed, [Fr(rng.randint(1, 40), rng.randint(1, 40)) for _ in ed]) for _ in range(3)]
    rigid_sets = []
    for r in range(1, N):
        for S in itertools.combinations(range(N), r):
            l, c = L.loops_edges(nv, ed, S)
            if c == 1 and r == D * l + 1:
                rigid_sets.append({v for e in S for v in ed[e]})
    classes = L.series_classes(pts[0].C, N)
    series_sets = []
    for Q in classes:
        for r in range(1, len(Q) + 1):
            for K in itertools.combinations(Q, r):
                if len(L.edge_components(nv, ed, K)) == 1:
                    series_sets.append({v for e in K for v in ed[e]})
    auts = automorphisms(nv, ed)
    loc = Counter()
    zero_of = {}
    for k in range(2, nv + 1):
        for W in itertools.combinations(range(nv), k):
            Ws = set(W)
            rigid = any(Ws <= X for X in rigid_sets)
            series = any(Ws <= X for X in series_sets)
            pred = rigid or series
            zero = True
            for K in pts[:2]:
                if K.W([generic(nv, W)] + [generic(nv) for _ in range(H - 1)], None):
                    zero = False
                    break
            if zero and not pred:
                zero = not pts[2].W([generic(nv, W)] + [generic(nv) for _ in range(H - 1)], None)
            zero_of[W] = zero
            loc["supports"] += 1
            loc["agree"] += (zero == pred)
            loc["zero"] += zero
            loc["nonzero"] += (not zero)
            loc["nonzero dipoles"] += (not zero and k == 2)
            loc["rigid"] += rigid
            loc["series, not rigid"] += (series and not rigid)
            loc["series, not rigid, |W|=2"] += (series and not rigid and k == 2)
            if not (zero == pred):
                log("   MISMATCH %s W=%s zero=%s rigid=%s series=%s" % (g["id"], W, zero, rigid, series))
    orbits = set()
    for W in zero_of:
        orbits.add(min(tuple(sorted(p[v] for v in W)) for p in auts))
    loc["support orbits"] = len(orbits)
    loc["nonzero orbits"] = sum(1 for o in orbits if not zero_of[o])
    loc["nonzero dipole orbits"] = sum(1 for o in orbits if not zero_of[o] and len(o) == 2)
    for k, v in loc.items():
        tot[k] += v
    log("   %s (H,T)=(%d,1), |Aut|=%d: %s" % (g["id"], H, len(auts), dict(loc)))
log("   total: %s" % dict(tot))
check("prop:A8atlas: Omega == 0 <=> W rigid or series, every support", tot["agree"] == tot["supports"],
      "%d/%d supports (%d zero, %d nonzero, %d nonzero dipoles); orbits under Aut: %d supports, %d nonzero, %d nonzero dipoles" %
      (tot["agree"], tot["supports"], tot["zero"], tot["nonzero"], tot["nonzero dipoles"], tot["support orbits"],
       tot["nonzero orbits"], tot["nonzero dipole orbits"]))
log("   series-not-rigid supports: %d (|W|=2: %d)" % (tot["series, not rigid"], tot["series, not rigid, |W|=2"]))
log("=" * 100)
log("v10d: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
