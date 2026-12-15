"""Certificates for the cores L_n = {simple, 2-connected, min degree >= 3, h <= n} (n = 3..NMAX).

L_n: simple members of atlas_lib.skeletons(h), h = 3..n (2-connected loopless multigraphs, delta >= 3,
cycle rank h, ear construction; completeness: RING.md, Lemma L).
Per core C, polynomial set {U_C} (U_C = sum_T prod_{e not in T} a_e):
  F1  plain Fubini reducible (Brown 0804.1660 Def. 13) along an order, unramified (Def. 16)
  C1  compatibility-graph reducible (Moore-Yeats 1708.01691 Def. 1), unramified
  F2  plain Fubini reducible, ramified at 2nd roots of unity (Brown 0804.1660 Sec. 4.4, p = 2)
  C2  compatibility-graph reducible, ramified at 2nd roots of unity
  --  none found within the search budget
first tier found in the order F1, C1, F2, C2 is recorded (order, set sizes, limit sets per step).

python3 certify_cores.py H I0 I1 [MAX_ORDERS BUDGET [TIERS [TAG]]]   -> cores_h{H}_{I0}-{I1}{TAG}.json (cores I0..I1-1 of rank H), log
TIERS: comma-separated, tried in order (default F1,C1,F2,C2); 'F1w2', 'C2w3', ...: superset sets of
  reduction.Window (intersection over the last w positions; a certificate for them is one for the exact sets).
"""
import json
import sys
import time
from pathlib import Path

import networkx as nx

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "subject" / "atlas"))
sys.path.insert(0, str(REPO / "code"))

import atlas_lib as A  # noqa: E402
import reduction as R  # noqa: E402

def canonical(nv, edges):
    cert, _lab, aut = A.canon(nv, [tuple(e) for e in edges])
    return [list(e) for e in cert], aut


def named():
    out = {}
    lib = {
        "K4": (4, [(a, b) for a in range(4) for b in range(a + 1, 4)]),
        "W4": (5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (1, 4)]),
        "prism": (6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]),
        "K33": (6, [(a, b) for a in range(3) for b in range(3, 6)]),
        "K5-e": (5, [(a, b) for a in range(5) for b in range(a + 1, 5) if (a, b) != (3, 4)]),
        "W5": (6, [(0, i) for i in range(1, 6)] + [(i, i % 5 + 1) for i in range(1, 6)]),
        "K5": (5, [(a, b) for a in range(5) for b in range(a + 1, 5)]),
        "K34": (7, [(a, b) for a in range(3) for b in range(3, 7)]),
        "V8": (8, [(i, (i + 1) % 8) for i in range(8)] + [(i, i + 4) for i in range(4)]),
        "cube": (8, [(0, 1), (1, 2), (2, 3), (0, 3), (4, 5), (5, 6), (6, 7), (4, 7), (0, 4), (1, 5), (2, 6), (3, 7)]),
        "K33+e": (6, [(a, b) for a in range(3) for b in range(3, 6)] + [(0, 1)]),
        "G610": (6, [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)]),
    }
    for name, (nv, edges) in lib.items():
        cert, _ = canonical(nv, edges)
        out[(nv, tuple(map(tuple, cert)))] = name
    return out


def cores(h):
    out = []
    for s, me, _perms in A.skeletons(h):
        es = [tuple(sorted(e)) for e in me]
        if len(set(es)) != len(es):
            continue
        cert, aut = canonical(s, es)
        out.append(dict(h=h, nv=s, ne=len(es), edges=cert, aut=aut))
    for i, c in enumerate(out):
        c["index"] = i
    return out


TIERS = {"F1": (R.Fubini, (-1,)), "C1": (R.CGFubini, (-1,)), "F2": (R.Fubini, (-1, 1)), "C2": (R.CGFubini, (-1, 1))}


def provider(tier, U, m):
    """tier 'F1','C1','F2','C2' (exact sets); 'F1w2', 'C2w3', ...: reduction.Window supersets, window w."""
    if "w" in tier:
        base, w = tier.split("w")
        kind, p = base[0], int(base[1])
        return R.Window([U], m, kind=kind, w=int(w)), ((-1,) if p == 1 else (-1, 1))
    cls, allowed = TIERS[tier]
    return cls([U], m), allowed


def certify(nv, edges, max_orders, budget, tiers=("F1", "C1", "F2", "C2")):
    m = len(edges)
    ctx = R.ctx_for(m)
    U = R.kirchhoff(nv, [tuple(e) for e in edges], ctx)
    tries = []
    for tier in tiers:
        t = time.time()
        prov, allowed = provider(tier, U, m)
        res = R.search_order(prov, m, allowed=allowed, max_orders=max_orders, budget=budget)
        tries.append(dict(tier=tier, found=res["order"] is not None, tested=res["tested"], steps=res["steps"],
                          seconds=round(time.time() - t, 1)))
        if res["order"] is not None:
            order = res["order"]
            ok, rep = R.unramified(res["sets"], order, allowed)
            assert ok
            for k in range(1, m):
                assert R.linear_in(prov.sets(order[:k - 1]), order[k - 1])
            omitted = [prov.omitted(order[:k]) for k in range(m - 1)]
            return dict(tier=tier, order=order, sizes=[len(S) for S in res["sets"]],
                        limits=[r["limits"] for r in rep], omitted=omitted, tries=tries)
    return dict(tier="--", tries=tries)


def main():
    h, i0, i1 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    max_orders = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
    budget = int(sys.argv[5]) if len(sys.argv) > 5 else 60000
    tiers = tuple(sys.argv[6].split(",")) if len(sys.argv) > 6 else ("F1", "C1", "F2", "C2")
    tag = sys.argv[7] if len(sys.argv) > 7 else ""
    t0 = time.time()
    nm = named()
    recs = []
    allc = cores(h)
    print("rank h=%d: %d simple cores; this run: indices %d..%d" % (h, len(allc), i0, min(i1, len(allc)) - 1))
    for c in allc[i0:i1]:
        t = time.time()
        G = nx.Graph([tuple(e) for e in c["edges"]])
        c["name"] = nm.get((c["nv"], tuple(map(tuple, c["edges"]))), "")
        c["planar"] = nx.check_planarity(G)[0]
        c["vw"] = R.vertex_width(c["nv"], [tuple(e) for e in c["edges"]])
        c["weight_bound"] = c["ne"] - 2
        c["A4_bound"] = min(2 * c["h"] - 3, 2 * c["nv"] - 5)
        c.update(certify(c["nv"], c["edges"], max_orders, budget, tiers))
        c["seconds"] = round(time.time() - t, 1)
        recs.append(c)
        print("h=%d #%d |V|=%d |E|=%d %-6s planar=%d vw=%d tier=%s order=%s limits=%s tries=%s %.1fs" % (
            c["h"], c["index"], c["nv"], c["ne"], c["name"], c["planar"], c["vw"], c["tier"], c.get("order"),
            c.get("limits"), [(x["tier"], x["found"], x["tested"]) for x in c["tries"]], c["seconds"]), flush=True)
    summary = {}
    for c in recs:
        summary.setdefault(c["h"], {}).setdefault(c["tier"], 0)
        summary[c["h"]][c["tier"]] += 1
    print("summary (h: tier counts):", json.dumps(summary, sort_keys=True))
    print("total %.1fs" % (time.time() - t0))
    (HERE / ("cores_h%d_%d-%d%s.json" % (h, i0, i1, tag))).write_text(json.dumps(
        dict(h=h, i0=i0, i1=i1, n_rank=len(allc), max_orders=max_orders, budget=budget, cores=recs), indent=1))


if __name__ == "__main__":
    main()
