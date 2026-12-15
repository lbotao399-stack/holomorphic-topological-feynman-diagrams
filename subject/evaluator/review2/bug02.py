"""bug02 (evaluate.py:986-989): sparsity-zero route returns exact 0 before the sources are validated.

README section 1/5: ValueError for input outside the definition of K_Gamma (lam None at H>0, float sources, wrong
row count, unbalanced nv rows).  On a non-admissible graph evaluate returns {} for every such lam; the same lam on an
admissible graph raises.  _sparsity_zero (line 987) runs before any source_vectors(G, lam, H) call.
"""
import common  # noqa: F401
from evaluate import evaluate

dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]   # (H,T)=(3,0), n=2, double edge: not admissible
tri = [(0, 1), (1, 2), (2, 0)]                                   # C_3 at (2,0): admissible control
bad = 0
for name, lam_dbl, lam_tri in [("lam=None", None, None),
                               ("float rows", [[0.5, 1.0, 0.0]] * 5, [[0.5, 1.0], [1, 2]]),
                               ("2 rows (nv-1 = 5 needed)", [[1, 0, 0]] * 2, [[1, 0]]),
                               ("nv rows, not balanced", [[1, 0, 0]] * 6, [[1, 0]] * 3)]:
    try:
        r = evaluate(dbl, 3, 0, lam_dbl)
        got = "value %s (%s)" % (r.value, r.method)
        bad += 1
    except Exception as e:  # noqa: BLE001
        got = "%s" % type(e).__name__
    try:
        evaluate(tri, 2, 0, lam_tri)
        ctl = "no error"
    except Exception as e:  # noqa: BLE001
        ctl = type(e).__name__
    print("%-26s non-admissible graph: %-32s | admissible control: %s (expected ValueError/TypeError)" % (name, got, ctl))
print("RESULT BUG reproduced (%d inputs accepted)" % bad if bad else "RESULT no failure")
