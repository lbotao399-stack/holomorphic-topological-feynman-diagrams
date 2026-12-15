"""One T = 0 case of bug09: D3n4-67, (H,T) = (3,0), section-H sources; argv[1] = 'atlas' (graphs.json labelling)
or 'relabelled' (vertex permutation, reversed edges R, edge permutation sig of sweep section H; factor +1)."""
import sys, time, resource
from fractions import Fraction as F
import common  # noqa: F401
from common import relabel, perm_sign
import fast
E0 = [tuple(e) for e in [[0, 1], [0, 6], [1, 7], [2, 3], [2, 8], [3, 9], [4, 6], [4, 9], [5, 7], [5, 8], [6, 8], [7, 9], [8, 9]]]
lam0 = [[F(x) for x in r] for r in [['4/3', '-1', '-3'], ['2', '-1/2', '-1/3'], ['2', '1/2', '-3/2'], ['-3', '3/2', '-2'], ['-6', '-2', '2'], ['2', '2', '3/2'], ['2', '-5/2', '5/3'], ['1', '-1', '-3'], ['5/3', '-5/3', '4/3']]]
perm, R, sig = [5, 6, 2, 1, 3, 9, 8, 4, 0, 7], [3, 4, 5, 6, 7, 11], [5, 7, 12, 2, 3, 8, 1, 11, 9, 0, 4, 10, 6]
H, T = 3, 0
E, lam = E0, lam0
if sys.argv[1] == "relabelled":
    E, lam = relabel(E0, lam0, H, perm)
    E = [(b, a) if e in R else (a, b) for e, (a, b) in enumerate(E)]
    E = [E[s] for s in sig]
c = perm_sign(perm) ** 3 * perm_sign(sig) ** 4 * (-1) ** (3 * len(R))
t0 = time.time()
v = fast.evaluate_fast(E, H, T, lam)
print("%s: fast %s [%s] %.1f s, maxrss %.0f MB (covariance factor %d)" % (sys.argv[1], {k: str(x) for k, x in v.items()},
      fast.LAST.get("route"), time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, c), flush=True)
