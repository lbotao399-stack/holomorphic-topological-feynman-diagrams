"""[chk] at q=3 the convergent monomials of W_n are exactly the cotree shifts 1+1_{E\\T} (T spanning tree)
and, for n>=4, the radial monomial (spokes 2, rims 1); count = L_{2n}-1 (Lucas), tau(W_n)=L_{2n}-2."""
import os, sys, itertools, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'cores'))
import wheel
from check_span_util import spanning_trees
def lucas(k):
    a, b = 2, 1
    for _ in range(k):
        a, b = b, a + b
    return a
t0 = time.time()
for n in range(3, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 11):
    conv = set()
    for al in itertools.product((1, 2), repeat=2 * n):
        if sum(al) != 3 * n:
            continue
        try:
            wheel.indices(al[:n], al[n:], 3)
        except ValueError:
            continue
        conv.add(al)
    trees = spanning_trees(n)
    shifts = {tuple(1 + (e not in T) for e in range(2 * n)) for T in trees}
    radial = tuple([2] * n + [1] * n)
    pred = shifts | ({radial} if n >= 4 else set())
    print('n=%2d convergent %6d  spanning trees %6d = L_2n-2: %s  set equality: %s  (%.1fs)'
          % (n, len(conv), len(trees), len(trees) == lucas(2 * n) - 2, conv == pred, time.time() - t0), flush=True)
