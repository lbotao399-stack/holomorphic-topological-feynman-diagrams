"""n = 5 check of fast.evaluate_fast (FAST.md section 4).  One entry per process (run_n5.sh).

python3 bench_n5.py list-stored                 vids of the stored n=5 C-entries of values_computed.json
python3 bench_n5.py list-extra K SEED [MAXW]    the admissible series-parallel n=5 graphs among the first K of a
                                                seeded shuffle of graphs.json (D = 2, 3; not stored); with MAXW:
                                                only those whose linear-minor blocks have widest Laplace layer
                                                <= MAXW (fast._mask_profile, sources of 'extra')
python3 bench_n5.py stored VID                  evaluate_fast vs stored exact value (canonical labels)
python3 bench_n5.py extra GRAPH_ID SEED         (H,T) = (D,0), integer sources in [-5,5] from SEED:
                                                spred tight plan (route 'sp')  vs  linear-minor numerator
                                                + chain collapse + period tables (route 'periods')
python3 bench_n5.py list-new K SEED             K random D=2, n=5 graphs of graphs.json without a stored
                                                (H,T) = (2,0) value, seeded shuffle
python3 bench_n5.py old GRAPH_ID SEED           (H,T) = (2,0), integer sources in [-5,5] from SEED:
                                                evaluate_fast  vs  htk.bulk_kernels.evaluate_bulk(route='periods')
Output: one line per call; times by time.perf_counter around each evaluate_fast call.
"""
import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import fast  # noqa: E402


def stored():
    values = json.load(open(REPO / "subject/atlas/values_computed.json"))["values"]
    return sorted((e for e in values if e["vid"].startswith("C")
                   and len(e["graph"]["edges"]) - e["graph"]["nv"] + 1 == 5), key=lambda e: e["vid"])


def sources(g, seed):
    rng = random.Random("%s/%d" % (g["id"], seed))
    return [[rng.randint(-5, 5) for _ in range(g["D"])] for _ in range(g["nv"] - 1)]


def widest(g, seed):
    """widest column-mask layer over the blocks of the T=0 linear-minor matrix (support pattern only)."""
    from htk.treeflow import tree_flow
    G = fast._graph(g["edges"])
    src = [list(r) for r in sources(g, seed)]
    src.append([-sum(r[a] for r in src) for a in range(g["D"])])
    flow = [[int(x) for x in row] for row in tree_flow(G, src)]
    M = fast.linear_minor_matrix(G.cycle_matrix(), src, flow, G.loops, G.ne)[0]
    b = None if M is None else fast._blocks(M)
    if b is None:
        return 0
    w = 0
    for blk in b[1]:
        order = fast._row_order(blk)
        w = max(w, fast._mask_profile([blk[i] for i in order]))
    return w


def main():
    cmd = sys.argv[1]
    if cmd == "list-stored":
        print(" ".join(e["vid"] for e in stored()))
        return
    if cmd == "list-extra":
        k, seed = int(sys.argv[2]), int(sys.argv[3])
        taken = {e["id"] for e in stored()}
        graphs = json.load(open(REPO / "subject/atlas/graphs.json"))["graphs"]
        pool = [g for g in graphs if g["n"] == 5 and g["D"] in (2, 3) and g["id"] not in taken]
        rng = random.Random(seed)
        rng.shuffle(pool)
        out = []
        for g in pool:
            if len(out) >= k:
                break
            G = fast._graph(g["edges"])
            if fast.admissible(G, g["D"]) and fast._is_sp(G, g["D"]) is not None:
                out.append(g["id"])
        if len(sys.argv) > 4:
            maxw = int(sys.argv[4])
            byid = {g["id"]: g for g in pool}
            out = [gid for gid in out if widest(byid[gid], seed) <= maxw]
        print(" ".join(out))
        return
    if cmd == "list-new":
        k, seed = int(sys.argv[2]), int(sys.argv[3])
        taken = {e["id"] for e in stored() if e["T"] == 0}
        graphs = json.load(open(REPO / "subject/atlas/graphs.json"))["graphs"]
        pool = sorted(g["id"] for g in graphs if g["n"] == 5 and g["D"] == 2 and g["id"] not in taken)
        random.Random(seed).shuffle(pool)
        print(" ".join(pool[:k]))
        return
    fast._worker()
    if cmd == "old":
        from fractions import Fraction
        from htk.bulk_kernels import evaluate_bulk
        gid, seed = sys.argv[2], int(sys.argv[3])
        g = next(x for x in json.load(open(REPO / "subject/atlas/graphs.json"))["graphs"] if x["id"] == gid)
        rng = random.Random("%s/%d" % (gid, seed))
        lam = [[rng.randint(-5, 5) for _ in range(2)] for _ in range(g["nv"] - 1)]
        G = fast._graph(g["edges"])
        t0 = time.perf_counter()
        v1 = fast.evaluate_fast(G, 2, 0, lam)
        t1 = time.perf_counter()
        route1 = fast.LAST.get("route")
        r = evaluate_bulk(G, [[Fraction(x) for x in row] for row in lam], H=2, T=0, route="periods")
        t2 = time.perf_counter()
        coeffs = getattr(r, "coefficients", None)
        if not isinstance(coeffs, dict):
            print("old %s NOEXACT fast %.3f s old %.3f s %s" % (gid, t1 - t0, t2 - t1, type(r).__name__))
            return
        v2 = fast._canonical(coeffs)
        print("old %s %s fast %.3f s (%s) old %.3f s labels=%s"
              % (gid, "AGREE" if v1 == v2 else "DIFFER", t1 - t0, route1, t2 - t1, ",".join(sorted(v1))),
              flush=True)
        return
    if cmd == "stored":
        e = next(x for x in stored() if x["vid"] == sys.argv[2])
        t0 = time.perf_counter()
        got = fast.evaluate_fast(e["graph"]["edges"], e["H"], e["T"], e["sources"])
        dt = time.perf_counter() - t0
        match = got == fast._canonical(e["value"])
        print("stored %s %s T=%d H=%d %s %.3f s route=%s labels=%s"
              % (e["vid"], e["id"], e["T"], e["H"], "OK" if match else "MISMATCH", dt,
                 fast.LAST.get("route"), ",".join(sorted(got))), flush=True)
        return
    if cmd == "extra":
        gid, seed = sys.argv[2], int(sys.argv[3])
        g = next(x for x in json.load(open(REPO / "subject/atlas/graphs.json"))["graphs"] if x["id"] == gid)
        D = g["D"]
        H, T = D, 0
        lam = sources(g, seed)
        t0 = time.perf_counter()
        v1 = fast.evaluate_fast(g["edges"], H, T, lam, route="sp")
        t1 = time.perf_counter()
        v2 = fast.evaluate_fast(g["edges"], H, T, lam, route="periods")
        t2 = time.perf_counter()
        print("extra %s D=%d %s sp %.3f s periods %.3f s core=%s labels=%s"
              % (gid, D, "AGREE" if v1 == v2 else "DIFFER", t1 - t0, t2 - t1,
                 fast.LAST.get("core"), ",".join(sorted(v1))), flush=True)
        return
    raise SystemExit("unknown command")


if __name__ == "__main__":
    main()
