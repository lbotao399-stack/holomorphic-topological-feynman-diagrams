"""Probe: fast on a series-parallel T=1 graph with n = 6 (2-tree on 8 vertices)."""
import time
import traceback
from fractions import Fraction as F

import common  # noqa: F401
from evaluate import evaluate
import fast

E = [(0, 1), (2, 0), (2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 3), (5, 4), (6, 4), (6, 5), (7, 5), (7, 6)]
lam = [[F(1)], [F(-2)], [F(0)], [F(3, 2)], [F(1)], [F(0)], [F(-1, 3)]]
t0 = time.time()
r = evaluate(E, 1, 1, lam)
print("evaluate", r.method, r.value, "%.1f s" % (time.time() - t0))
t0 = time.time()
try:
    print("fast", fast.evaluate_fast(E, 1, 1, lam), fast.LAST)
except Exception as e:  # noqa: BLE001
    print("fast EXC", type(e).__name__, e, "%.1f s" % (time.time() - t0))
    traceback.print_exc()
