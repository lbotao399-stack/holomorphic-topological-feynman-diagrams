"""Quick probes (scratch, review2)."""
import random
import traceback
from fractions import Fraction as F

import common  # noqa: F401
from evaluate import evaluate, cost_estimate
import fast


def tryit(label, fn):
    try:
        r = fn()
        print(label, "->", r if not hasattr(r, "value") else (r.method, r.kind, r.value))
    except Exception as e:  # noqa: BLE001
        print(label, "-> EXC", type(e).__name__, str(e)[:200])


# 1. cost_estimate on a non-tight tree
tryit("cost_estimate path2 (1,0)", lambda: cost_estimate([(0, 1), (1, 2)], 1, 0, [[1], [2]])["route"])
tryit("evaluate path2 (1,0)", lambda: evaluate([(0, 1), (1, 2)], 1, 0, [[1], [2]]))
# 2. cost_estimate with cutoffs + method oracle
th = [(0, 1), (0, 1), (0, 1)]
tryit("cost_estimate theta (0,1) cutoffs oracle", lambda: cost_estimate(th, 0, 1, None, cutoffs=(2, 14), method="oracle")["route"])
tryit("evaluate theta (0,1) cutoffs oracle", lambda: evaluate(th, 0, 1, None, cutoffs=(2, 14), method="oracle"))
# 3. fast at D=1 bigon-type graphs
for H, T, E in [(1, 0, [(0, 1)] * 3), (0, 1, [(0, 1)] * 3), (1, 0, [(0, 1)] * 2), (1, 0, [(0, 1), (1, 0), (0, 1)])]:
    lam = [[F(3, 2)]] if H else None
    tryit("evaluate %s (%d,%d)" % (E, H, T), lambda: evaluate(E, H, T, lam))
    tryit("fast     %s (%d,%d)" % (E, H, T), lambda: fast.evaluate_fast(E, H, T, lam))
