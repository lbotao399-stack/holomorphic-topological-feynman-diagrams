"""bug06 (evaluate.py cost_estimate, lines 1188-1214 at review): cost_estimate predicts a route for inputs that
evaluate() rejects (README 6.1: 'route evaluate() takes').
(a) n = 0 checked before tightness / connectivity: 2-edge tree, disconnected graph -> 'single-edge';
(b) cutoffs with method='oracle' -> 'fourier-boundary'; (c) kappa at T=0; (d) unknown method -> a route.
"""
import common  # noqa: F401
from evaluate import evaluate, cost_estimate

tri, lam = [(0, 1), (1, 2), (2, 0)], [[1, 2], [3, 4]]
bad = 0
for name, a, kw in [("2-edge tree (1,0)", ([(0, 1), (1, 2)], 1, 0, [[1], [2]]), {}),
                    ("disconnected, loops=0 (1,0)", ([(0, 1), (2, 3), (2, 3)], 1, 0, [[1], [2], [3]]), {}),
                    ("theta (0,1) cutoffs+oracle", ([(0, 1)] * 3, 0, 1, None), dict(cutoffs=(2, 14), method="oracle")),
                    ("C_3 (2,0) kappa at T=0", (tri, 2, 0, lam), dict(kappa=[[1], [2]])),
                    ("C_3 (2,0) method='bogus'", (tri, 2, 0, lam), dict(method="bogus"))]:
    try:
        ce = "route %s" % cost_estimate(*a, **kw)["route"]
    except Exception as e:  # noqa: BLE001
        ce = type(e).__name__
    try:
        ev = "method %s" % evaluate(*a, **kw).method
    except Exception as e:  # noqa: BLE001
        ev = "%s: %s" % (type(e).__name__, str(e)[:60])
    bad += ce.startswith("route") and not ev.startswith("method")
    print("%-28s cost_estimate: %-24s evaluate: %s" % (name, ce, ev))
print("RESULT BUG reproduced (%d mismatches)" % bad if bad else "RESULT no failure")
