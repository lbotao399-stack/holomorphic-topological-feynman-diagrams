import faulthandler, sys, time, traceback
from fractions import Fraction as F
import common  # noqa
import fast
faulthandler.dump_traceback_later(40, repeat=True, file=sys.stderr)
E = [(0, 1), (2, 0), (2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 3), (5, 4), (6, 4), (6, 5), (7, 5), (7, 6)]
lam = [[F(1)], [F(-2)], [F(0)], [F(3, 2)], [F(1)], [F(0)], [F(-1, 3)]]
t0 = time.time()
try:
    print("fast default", fast.evaluate_fast(E, 1, 1, lam), fast.LAST, "%.1f s" % (time.time() - t0), flush=True)
except Exception as e:
    print("fast default EXC", type(e).__name__, e, "%.1f s" % (time.time() - t0), flush=True)
    traceback.print_exc()
