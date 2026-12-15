"""bug03 (evaluate.py:389): word slots are truncated with int(); a non-integer edge or component index is silently
rounded toward zero instead of raising ValueError (README section 1: 0 <= i < H, edge in 0..N-1).
Input: C_3 at (2,0), word [(0.7, 0)] -> evaluated as [(0, 0)]; word [(1, 1.9)] -> [(1, 1)].
"""
import common  # noqa: F401
from evaluate import evaluate

tri, lam = [(0, 1), (1, 2), (2, 0)], [[1, 2], [3, 4]]
bad = 0
for w, w0 in [([(0.7, 0)], [(0, 0)]), ([(1, 1.9)], [(1, 1)]), ({(0.5, 0): 1}, [(0, 0)])]:
    try:
        r = evaluate(tri, 2, 0, lam, word=w).value
        bad += 1
        print("word %-14s -> %s  (= word %s: %s); expected ValueError" % (w, r, w0, evaluate(tri, 2, 0, lam, word=w0).value))
    except ValueError as e:
        print("word %-14s -> ValueError %s" % (w, e))
print("RESULT BUG reproduced" if bad else "RESULT no failure")
