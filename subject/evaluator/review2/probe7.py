import faulthandler, sys, time
from fractions import Fraction as F
import common  # noqa
import fast, t1mod
faulthandler.dump_traceback_later(15, repeat=True, file=sys.stdout)
E = [(4, 8), (7, 2), (2, 0), (8, 6), (1, 5), (3, 4), (9, 5), (6, 0), (1, 7), (8, 1), (2, 9), (0, 3), (9, 4)]
lam = [[F(x) for x in r] for r in [['-3/2', '-5/4'], ['-5/4', '-1'], ['1', '5/2'], ['-5/4', '0'], ['2/3', '-2/3'], ['2', '0'], ['0', '-5/3'], ['-2', '-2'], ['1/4', '0']]]
G = fast._graph(E)
from htk.series import series_chains
print("chains", [len(c.edges) for c in series_chains(G)], flush=True)
t0 = time.time()
info = {}
res = t1mod.t1_numerator(G, lam, 2, stats=info, max_support=fast.T1_MAX_SUPPORT)
print("t1_numerator ->", None if res is None else len(res[0]), info, "%.1f s" % (time.time() - t0), flush=True)
