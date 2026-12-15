import sys, time, resource
from fractions import Fraction as F
import common  # noqa
import fast
which = sys.argv[1]
src = [[(pow(v + 2, a + 1, 23)) - 11 for a in range(2)] for v in range(9)]
if which == "C0329":
    E = [(0, 4), (0, 5), (1, 4), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 7), (5, 8), (6, 9), (7, 9), (8, 9)]
    lam = src
elif which == "mine-int":
    E = [(4, 8), (7, 2), (2, 0), (8, 6), (1, 5), (3, 4), (9, 5), (6, 0), (1, 7), (8, 1), (2, 9), (0, 3), (9, 4)]
    lam = src
else:
    E = [(4, 8), (7, 2), (2, 0), (8, 6), (1, 5), (3, 4), (9, 5), (6, 0), (1, 7), (8, 1), (2, 9), (0, 3), (9, 4)]
    lam = [[F(x) for x in r] for r in [['-3/2', '-5/4'], ['-5/4', '-1'], ['1', '5/2'], ['-5/4', '0'], ['2/3', '-2/3'], ['2', '0'], ['0', '-5/3'], ['-2', '-2'], ['1/4', '0']]]
t0 = time.time()
v = fast.evaluate_fast(E, 2, 1, lam)
print(which, "fast", v, fast.LAST.get("route"), "%.1f s" % (time.time() - t0), "maxrss %.0f MB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20), flush=True)
