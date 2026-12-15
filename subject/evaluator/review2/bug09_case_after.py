"""Finding 9 after the fix (REVIEW2.md 'Fixes'): one labelling per process.
argv: C0329 SEED | D3n4-67 SEED | D3n4-67 R   (SEED 0: atlas / graphs.json labelling; random vertex permutation,
reversed edges, edge permutation from SEED; R: the relabelling of bug09_case_t0.py).
Prints: case, labelling, a priori estimate of the default basis (= basis before the fix) and of the chosen basis,
time, maxrss, value = transformed reference (C0329: values_computed.json; D3n4-67: fast before the fix, bug09.log)."""
import random, sys, time, resource
from fractions import Fraction as F
import common  # noqa: F401
from common import relabel, perm_sign, scale, same
import fast
case, lab = sys.argv[1], sys.argv[2]
if case == "C0329":
    E0 = [(0, 4), (0, 5), (1, 4), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 7), (5, 8), (6, 9), (7, 9), (8, 9)]
    lam0 = [[F(pow(v + 2, a + 1, 23) - 11) for a in range(2)] for v in range(9)]
    want0 = {"pi^2": F(356621172277, 972000), "pi^4": F(-54599867389, 1935360)}
    H, T = 2, 1
else:
    E0 = [tuple(e) for e in [[0, 1], [0, 6], [1, 7], [2, 3], [2, 8], [3, 9], [4, 6], [4, 9], [5, 7], [5, 8], [6, 8],
                             [7, 9], [8, 9]]]
    lam0 = [[F(x) for x in r] for r in [['4/3', '-1', '-3'], ['2', '-1/2', '-1/3'], ['2', '1/2', '-3/2'],
                                        ['-3', '3/2', '-2'], ['-6', '-2', '2'], ['2', '2', '3/2'], ['2', '-5/2', '5/3'],
                                        ['1', '-1', '-3'], ['5/3', '-5/3', '4/3']]]
    want0 = {"1": F(-885198419787064199, 4936942338048000), "z3": F(19275710653193, 95234227200)}
    H, T = 3, 0
D = H + T
E, lam, c = E0, lam0, 1
if lab == "R":
    perm, R, sig = [5, 6, 2, 1, 3, 9, 8, 4, 0, 7], [3, 4, 5, 6, 7, 11], [5, 7, 12, 2, 3, 8, 1, 11, 9, 0, 4, 10, 6]
elif lab != "0":
    rng = random.Random(int(lab))
    perm = list(range(10)); rng.shuffle(perm)
    R = [e for e in range(13) if rng.random() < 0.5]
    sig = list(range(13)); rng.shuffle(sig)
if lab != "0":
    E, lam = relabel(E0, lam0, H, perm)
    E = [(b, a) if e in R else (a, b) for e, (a, b) in enumerate(E)]
    E = [E[s] for s in sig]
    c = perm_sign(perm) ** D * perm_sign(sig) ** (D + 1) * (-1) ** (D * len(R))
t0 = time.time()
v = fast.evaluate_fast(E, H, T, lam)
dt = time.time() - t0
b = fast.LAST.get("basis", {})
print("row %s %s default-basis-estimate %.3g chosen-estimate %.3g candidates %d time %.1f s maxrss %.0f MB route %s "
      "value=eps*reference %s" % (case, "atlas" if lab == "0" else ("reviewer" if lab == "R" else "seed " + lab),
                                  b.get("default_estimate", 0), b.get("estimate", 0), b.get("candidates", 0), dt,
                                  resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, fast.LAST.get("route"),
                                  same(v, scale(want0, c))), flush=True)
