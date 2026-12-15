"""bug07 (t1mod.py:105-106, 231-232; fast.py:698-700): T = 1, non-series-parallel graph, degenerate sources: all
zero, one vanishing component, or sources at one vertex / one vertex pair.  K = 0 here (evaluate: {}, routes
'zero-polynomial' / 'saved-source-polynomial'; all-zero or zero-component: K is homogeneous of degree n in every
component).  fast's modular route raises ArithmeticError ('A_0 not of full rank' or 'calibration failed'), called
without try for non-SP graphs (no fallback to 1.5 or to 0).
"""
from fractions import Fraction as F
import json

import common
import fast
from evaluate import evaluate

gs = {g["id"]: g for g in json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]}
bad = 0
for gid, H in [("D2n4-1", 1), ("D3n2-1", 2)]:
    g = gs[gid]
    E = [tuple(e) for e in g["edges"]]
    nv = g["nv"]
    for name, lam in [("all zero", [[F(0)] * H for _ in range(nv - 1)]),
                      ("component 0 zero", [[F(0)] + [F(v + 1, 2)] * (H - 1) for v in range(nv - 1)])]:
        if name == "component 0 zero" and H < 2:
            continue
        ev = evaluate(E, H, 1, lam)
        try:
            fv = fast.evaluate_fast(E, H, 1, lam)
            fs = "%s [%s]" % (fv, fast.LAST.get("route"))
            bad += fv != {}
        except Exception as e:  # noqa: BLE001
            fs = "%s: %s" % (type(e).__name__, e)
            bad += 1
        print("%s sp=%s (H,T)=(%d,1) sources %-17s evaluate %s [%s] | fast %s" % (gid, g["sp"], H, name, ev.value,
                                                                              ev.method, fs))
# non-SP T=1 with H=2: one vanishing component (K = 0 by homogeneity; evaluate not run: expensive class D3n4)
g = gs["D3n4-2"]
E = [tuple(e) for e in g["edges"]]
lam = [[F(0), F(v + 1, 2)] for v in range(g["nv"] - 1)]
try:
    fv = fast.evaluate_fast(E, 2, 1, lam)
    print("D3n4-2 sp=False (H,T)=(2,1) sources component 0 zero  expected {} | fast %s [%s]" % (fv, fast.LAST.get("route")))
    bad += fv != {}
except Exception as e:  # noqa: BLE001
    print("D3n4-2 sp=False (H,T)=(2,1) sources component 0 zero  expected {} | fast %s: %s" % (type(e).__name__, e))
    bad += 1
for gid, lam in [("D2n4-5", [[F(0)], [F(1, 3)], [F(0)], [F(0)], [F(0)]]),          # one vertex
                 ("D2n4-5", [[F(0)], [F(0)], [F(3, 2)], [F(0)], [F(-3, 2)]]),       # pair
                 ("D2n4-12", [[F(1)], [F(0)], [F(0)], [F(0)], [F(0)]])]:            # pair (0, root)
    E = [tuple(e) for e in gs[gid]["edges"]]
    ev = evaluate(E, 1, 1, lam)
    try:
        fv = fast.evaluate_fast(E, 1, 1, lam)
        fs = "%s [%s]" % (fv, fast.LAST.get("route"))
        bad += fv != ev.value
    except Exception as e:  # noqa: BLE001
        fs = "%s: %s" % (type(e).__name__, e)
        bad += 1
    print("%s sp=False (H,T)=(1,1) lam=%s  evaluate %s [%s] | fast %s" % (gid, [str(r[0]) for r in lam], ev.value, ev.method, fs))
print("RESULT BUG reproduced (%d)" % bad if bad else "RESULT no failure")
