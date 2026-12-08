"""Independent check of regulator-free prism table entries at q = 7, 8 through graphical functions
on the planar dual K5-e (graphical/seq.py, d = 2q):
    I_q(prism; alpha) = I_q(K5-e; q - alpha o pi^{-1}),   pi: prism edge -> dual K5-e edge.
The table values come from relations T, I, B, S (cores/msys.py, assembly/build_tables.py) with
wheel/K4 boundary data; the graphical route uses neither those relations nor the prism graph.
usage: python3 xcheck_prism_dual.py Q NSAMPLES SEED [MAXAPPENDS]"""
import json
import os
import random
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CG = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(CG, 'graphical'))
sys.path.insert(1, os.path.join(CG, 'cores'))
import seq        # noqa: E402
import mzv        # noqa: E402
from validate import to_labels  # noqa: E402

PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
K5E = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4))   # fiveloop/skel5.json
TA, TB, SS = 3, 4, (0, 1, 2)


def dual_map():
    d = {}
    for i in range(3):
        j = (i + 1) % 3
        d[frozenset((i, j))] = frozenset((TA, SS[i]))
        d[frozenset((3 + i, 3 + j))] = frozenset((TB, SS[i]))
        d[frozenset((i, 3 + i))] = frozenset((SS[(i - 1) % 3], SS[i]))
    idx = {frozenset(e): k for k, e in enumerate(K5E)}
    return [idx[d[frozenset(e)]] for e in PRISM]


def main():
    q = int(sys.argv[1])
    ns = int(sys.argv[2])
    seed = int(sys.argv[3])
    maxapp = int(sys.argv[4]) if len(sys.argv) > 4 else 99
    path = os.path.join(CG, 'cores', 'tables', 'prism_q%d.json' % q)
    if not os.path.exists(path):
        path = os.path.join(CG, 'assembly', 'tables', 'prism_q%d.json' % q)
    tab = json.load(open(path))['values']
    pi = dual_map()
    assert sorted(pi) == list(range(9))
    rng = random.Random(seed)
    rng.shuffle(tab)
    done = 0
    for alpha, val in tab:
        if done >= ns:
            break
        if len(val) < 3:          # generic entries only: 1, z3, z5 all nonzero
            continue
        beta = [0] * 9
        for e, a in enumerate(alpha):
            beta[pi[e]] = q - a
        cands = seq.plans_for(list(K5E), beta, q)
        if not cands or cands[0]['appends'] > maxapp:
            continue
        t = time.time()
        v, pl = seq.period(list(K5E), beta, q)
        lab = to_labels(v)
        ref = {k: F(x) for k, x in val.items()}
        ok = (lab == ref)
        done += 1
        print('q=%d prism alpha=%s  K5-e beta=%s  graphical: %s  (%.1fs, %s, %d appends)  table: %s  %s' % (
            q, alpha, beta, mzv.tostr(v), time.time() - t, pl['route'], pl['appends'],
            {k: str(x) for k, x in ref.items()}, 'OK' if ok else 'MISMATCH'), flush=True)
    print('source table:', os.path.relpath(path, CG))


if __name__ == '__main__':
    main()
