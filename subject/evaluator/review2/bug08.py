"""bug08 (t1mod.py:443 and 629-630; fast.py:698-708): T = 1 modular route on a non-series-parallel graph with large
rational sources.  The CRT loop stops after 60 primes ('rational reconstruction did not stabilize') and the Wang bound
int((M // 2) ** 0.5) converts M to float (OverflowError once M > 2^1024, i.e. after ~41 primes of 25 bits).  Neither
is caught in evaluate_fast for non-SP graphs, and the symbolic polarization route (FAST.md 1.5), which handles the
same input exactly, is not tried.
Input: prism D2n4-1, (H,T) = (1,1), sources lam_v = a_v / q_v with |a_v| ~ 1e40, q_v distinct primes ~ 1e12.
Expected: evaluate() (saved-source-polynomial, exact) = fast route='symbolic'.
"""
from fractions import Fraction as F
import json
import time

import common
import fast
from evaluate import evaluate

gs = {g["id"]: g for g in json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]}
g = gs["D2n4-1"]
E = [tuple(e) for e in g["edges"]]
qs = [1000000000039, 1000000000061, 1000000000063, 1000000000091, 1000000000121]
nums = [12345678901234567890123456789012345678901, -98765432109876543210987654321098765432109,
        31415926535897932384626433832795028841971, -27182818284590452353602874713526624977572,
        16180339887498948482045868343656381177203]
lam = [[F(a, q)] for a, q in zip(nums, qs)]
t0 = time.time()
ev = evaluate(E, 1, 1, lam).value
print("evaluate (%s): pi^2 coefficient has %d-digit numerator  [%.1f s]" % ("exact", len(str(ev.get("pi^2", F(0)).numerator)),
                                                                              time.time() - t0))
t0 = time.time()
sym = fast.evaluate_fast(E, 1, 1, lam, route="symbolic")
print("fast route='symbolic' = evaluate: %s  [%.1f s]" % (common.same(sym, ev), time.time() - t0))
t0 = time.time()
try:
    fv = fast.evaluate_fast(E, 1, 1, lam)
    print("fast default (t1mod) = evaluate: %s [%s]  [%.1f s]" % (common.same(fv, ev), fast.LAST.get("route"), time.time() - t0))
    print("RESULT no failure" if common.same(fv, ev) else "RESULT BUG reproduced (wrong value)")
except ArithmeticError as e:
    print("fast default (t1mod): %s: %s  [%.1f s]" % (type(e).__name__, e, time.time() - t0))
    print("RESULT BUG reproduced")

# control (bug08_with_control.log, 198 s): D3n4-2 (2,1), numerators in [-1000,1000], denominators in [1,1000]:
# t1mod = symbolic (no failure); the failure needs coefficients beyond ~41 primes of 25 bits.
