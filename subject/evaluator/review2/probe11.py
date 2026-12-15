"""C0329 (D3n4-183, (2,1), atlas sources) under a random vertex relabelling / edge permutation / reversal."""
import random, sys, time, resource
from fractions import Fraction as F
import common
from common import relabel, perm_sign, scale, same
import fast, faulthandler
faulthandler.dump_traceback_later(40, repeat=False, file=sys.stdout)
seed = int(sys.argv[1])
E0 = [(0, 4), (0, 5), (1, 4), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 7), (5, 8), (6, 9), (7, 9), (8, 9)]
lam0 = [[F(pow(v + 2, a + 1, 23) - 11) for a in range(2)] for v in range(9)]
want0 = {"pi^2": F(356621172277, 972000), "pi^4": F(-54599867389, 1935360)}
rng = random.Random(seed)
perm = list(range(10)); rng.shuffle(perm)
E, lam = relabel(E0, lam0, 2, perm)
sig = list(range(13)); rng.shuffle(sig)
E = [E[s] for s in sig]
want = scale(want0, perm_sign(perm) ** 3 * perm_sign(sig) ** 4)
print("seed", seed, "E =", E, flush=True)
t0 = time.time()
v = fast.evaluate_fast(E, 2, 1, lam)
print("seed %d: fast = expected %s [%s] %.1f s maxrss %.0f MB" % (seed, same(v, want), fast.LAST.get("route"), time.time() - t0,
      resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20), flush=True)
