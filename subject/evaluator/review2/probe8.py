import faulthandler, sys, time, resource
from fractions import Fraction as F
import common  # noqa
import fast
faulthandler.dump_traceback_later(6, repeat=True, file=sys.stdout)
E = [(4, 8), (7, 2), (2, 0), (8, 6), (1, 5), (3, 4), (9, 5), (6, 0), (1, 7), (8, 1), (2, 9), (0, 3), (9, 4)]
lam = [[F(x) for x in r] for r in [['-3/2', '-5/4'], ['-5/4', '-1'], ['1', '5/2'], ['-5/4', '0'], ['2/3', '-2/3'], ['2', '0'], ['0', '-5/3'], ['-2', '-2'], ['1/4', '0']]]
t0 = time.time()
v = fast.evaluate_fast(E, 2, 1, lam)
print("fast", v, fast.LAST, "%.1f s" % (time.time() - t0), "maxrss %.0f MB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20), flush=True)
