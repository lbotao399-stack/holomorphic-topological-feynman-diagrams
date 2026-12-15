"""bug01 (fast.py:686-690, t1mod.py:199-200): series-parallel graph at T=1, n=6 -> ValueError instead of the sp route.

FAST.md 1.8: "SP with T = 1 or H >= 6 => 1.3/1.4/1.5 first, 1.2 if a period is missing".  The periods-first branch
catches ArithmeticError only; t1mod.batch raises ValueError for n not in {2,4}.
Input: banana with 7 parallel edges, (H,T) = (0,1), n = 6.  Expected pi^3 (evaluate, fast route='sp').
"""
import common  # noqa: F401
import fast
from evaluate import evaluate

E = [(0, 1)] * 7
want = evaluate(E, 0, 1, None).value
print("expected (evaluate):        ", want)
print("fast route='sp':            ", fast.evaluate_fast(E, 0, 1, None, route="sp"))
try:
    print("fast default:               ", fast.evaluate_fast(E, 0, 1, None))
    print("RESULT no failure")
except ValueError as e:
    print("fast default: ValueError    ", e)
    print("RESULT BUG reproduced")
