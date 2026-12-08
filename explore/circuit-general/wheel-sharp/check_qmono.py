"""[chk] formal spans at q=3,4,5,6 and nesting P_q <= P_{q+1}, q=3,4,5.
(a) all convergent integer monomials of W_n at q (full enumeration): formal rank and inclusion
    P_3 <= P_4 <= P_5 <= P_6 (as Q-subspaces of the coefficient space of 1, zeta(3), ..., zeta(2n-3));
(b) exact dimension-shift identity I_q(alpha) = sum_T I_{q+1}(alpha + 1_{E\\T}) on random monomials."""
import os, sys, time, itertools, random
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'cores'))
import wheel
import flint
from check_span_util import spanning_trees, fq

def comps(total, k, lo, hi):
    if k == 0:
        if total == 0:
            yield ()
        return
    for v in range(max(lo, total - hi * (k - 1)), min(hi, total - lo * (k - 1)) + 1):
        for r in comps(total - v, k - 1, lo, hi):
            yield (v,) + r

def span_vectors(n, q):
    seen = {}
    for rim in itertools.product(range(1, q), repeat=n):
        if sum(rim) <= q:
            continue
        for sp in comps(n * q - sum(rim), n, 1, q - 1):
            try:
                h, f = wheel.indices(sp, rim, q)
            except ValueError:
                continue
            seen.setdefault((h, f), 1)
    vecs = []
    for (h, f) in seen:
        vecs.append({w: f * F(c) for w, c in wheel.period(q, h)})
    return vecs

def mat(vecs, n):
    ws = [0] + list(range(3, 2 * n - 2, 2))
    return flint.fmpq_mat([[fq(v.get(w, 0)) for w in ws] for v in vecs]) if vecs else None

t0 = time.time()
plan = {3: range(3, 11), 4: range(3, 9), 5: range(3, 7), 6: range(3, 6)}
spaces = {}
for q, ns in plan.items():
    for n in ns:
        vecs = span_vectors(n, q)
        M = mat(vecs, n)
        spaces[n, q] = vecs
        print('q=%d n=%d distinct (histogram,factor) %4d  formal rank %d  (n-1=%d)  %.1fs'
              % (q, n, len(vecs), M.rank(), n - 1, time.time() - t0), flush=True)
for n in range(3, 10):
    for q in (3, 4, 5):
        if (n, q) in spaces and (n, q + 1) in spaces:
            A, B = spaces[n, q], spaces[n, q + 1]
            print('n=%d: P_%d subset P_%d: %s' % (n, q, q + 1, mat(A + B, n).rank() == mat(B, n).rank()))

# (b) dimension shift on random monomials
random.seed(1)
def random_monomial(n, q):
    while True:
        rim = [random.randint(1, q - 1) for _ in range(n)]
        if sum(rim) <= q:
            continue
        rest = n * q - sum(rim)
        if not (n <= rest <= n * (q - 1)):
            continue
        sp = [1] * n
        for _ in range(rest - n):
            i = random.choice([j for j in range(n) if sp[j] < q - 1])
            sp[i] += 1
        try:
            wheel.indices(sp, rim, q)
            return sp, rim
        except ValueError:
            continue
cnt = 0; bad = 0
for n in range(3, 7):
    trees = spanning_trees(n)
    for q in ((3, 4, 5) if n <= 5 else (3, 4)):
        for _ in range(4):
            sp, rim = random_monomial(n, q)
            lhs = wheel.integrate(sp, rim, q)
            rhs = {}
            for Tr in trees:
                al = list(sp) + list(rim)
                al = [al[e] + (e not in Tr) for e in range(2 * n)]
                for w, c in wheel.integrate(al[:n], al[n:], q + 1).items():
                    rhs[w] = rhs.get(w, 0) + c
            rhs = {w: c for w, c in rhs.items() if c}
            cnt += 1; bad += lhs != rhs
print('(b) dimension shift q->q+1 (q=3,4: n=3..6; q=5: n=3..5): %d random monomials, failures %d' % (cnt, bad))
print('total %.1f s' % (time.time() - t0))
