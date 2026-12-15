"""bug05 (fast.py:638-654 _lam_rows): fast source validation differs from evaluate/htk.source_vectors.
(a) dict with a root row that does not balance: root row silently dropped (htk: ValueError 'sources do not sum to
    zero'); (b) float sources: converted with Fraction(float) (binary expansion), value returned (evaluate: TypeError);
(c) lam given at H=0: ignored (evaluate: ValueError).
"""
from fractions import Fraction as F
import common  # noqa: F401
import fast
from evaluate import evaluate

tri = [(0, 1), (1, 2), (2, 0)]
bad = 0
for name, args in [("dict, unbalanced root", (tri, 2, 0, {0: [1, 2], 1: [3, 4], 2: [0, 0]})),
                   ("float 0.1", (tri, 2, 0, [[0.1, 1], [3, 4]])),
                   ("lam at H=0", ([(0, 1)] * 3, 0, 1, [[5]]))]:
    try:
        ev = "value %s" % evaluate(*args).value
    except Exception as e:  # noqa: BLE001
        ev = type(e).__name__
    try:
        fv = "value %s" % fast.evaluate_fast(*args)
        bad += ev.startswith(("ValueError", "TypeError"))
    except Exception as e:  # noqa: BLE001
        fv = type(e).__name__
    print("%-24s evaluate: %-12s fast: %s" % (name, ev, fv))
print("exact value at lam=[[1/10,1],[3,4]]:", fast.evaluate_fast(tri, 2, 0, [[F(1, 10), 1], [3, 4]]))
print("RESULT BUG reproduced (%d inputs accepted by fast, rejected by evaluate)" % bad if bad else "RESULT no failure")
