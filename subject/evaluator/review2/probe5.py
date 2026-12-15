import faulthandler, sys, time, traceback
from fractions import Fraction as F
import common  # noqa
import fast
from evaluate import evaluate
faulthandler.dump_traceback_later(100, repeat=False, file=sys.stderr)
for N in (3, 5, 7):
    E = [(0, 1)] * N
    t0 = time.time()
    r = evaluate(E, 0, 1, None)
    print("N=%d evaluate" % N, r.method, r.value, "%.1f s" % (time.time() - t0), flush=True)
    for route in (None, "sp"):
        t0 = time.time()
        try:
            print("   fast route=%s" % route, fast.evaluate_fast(E, 0, 1, None, route=route), fast.LAST.get("route"), "%.1f s" % (time.time() - t0), flush=True)
        except Exception as e:
            print("   fast route=%s EXC" % route, type(e).__name__, e, "%.1f s" % (time.time() - t0), flush=True)
