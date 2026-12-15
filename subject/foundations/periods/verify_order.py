"""Replay of stored certificates without search: for each core in cores_h*.json with tier F1/F2/C1/C2,
recompute the sets along the stored order only, check linearity at every step, the unramified condition,
and the stored set sizes and limit sets.

python3 verify_order.py cores_h5_7-8.json [more json files]
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import certify_cores as CC  # noqa: E402
import reduction as R  # noqa: E402

bad = 0
for fn in sys.argv[1:]:
    d = json.loads((HERE / fn).read_text())
    for c in d["cores"]:
        tier = c.get("tier", "--")
        if tier == "--":
            print("%s #%d %s: no certificate" % (fn, c["index"], c.get("name", "")), flush=True)
            continue
        m = len(c["edges"])
        U = R.kirchhoff(c["nv"], [tuple(e) for e in c["edges"]], R.ctx_for(m))
        prov, allowed = CC.provider(tier, U, m)
        order = c["order"]
        sets = [prov.sets(order[:k]) for k in range(m - 1)]
        lin = all(sets[k] is not None and R.linear_in(sets[k], order[k]) for k in range(m - 1))
        ok, rep = R.unramified(sets, order, allowed)
        sizes = [len(S) for S in sets]
        lims = [r["limits"] for r in rep]
        same = sizes == c["sizes"] and lims == c["limits"]
        res = lin and ok and same
        bad += not res
        print("%s #%d %-6s tier=%s linear=%s unramified=%s sizes/limits as stored=%s -> %s" % (
            fn, c["index"], c.get("name", ""), tier, lin, ok, same, "PASS" if res else "FAIL"), flush=True)
print("verify_order: %s" % ("PASS" if bad == 0 else "FAIL %d" % bad))
