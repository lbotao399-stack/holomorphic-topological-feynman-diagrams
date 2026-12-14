"""Q~_3, Q~_4 (n4su2.py, same fan formula): sum_{a+b=n} Q~_a Q~_b = 0 for n = 3, 4 on random words (full complex,
undifferentiated c kept), letters biased to large theta-degree so that Q~_3, Q~_4 act; kappa_n forced = 1;
[Q~_n, symmetry] = 0."""
import random
import sys
import time
from fractions import Fraction as F

import n4su2 as N

t0 = time.time()
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 40
JW = [0, 1, 1, 1, 3, 3, 3, 6]          # weights of J = 0..7 (bias to b = x_123 and x_ij)
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all &= bool(ok)
    print("[%s] %s %s" % ("ok" if ok else "FAIL", name, extra), flush=True)


def add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            N.padd(out, k, v)
    return out


def rand_word(Y, maxjet):
    while True:
        xs = [N.lid(random.choices(range(8), JW)[0], random.randint(0, maxjet), random.randint(0, maxjet), random.randrange(3))
              for _ in range(Y)]
        s, m = N.ksort(xs)
        if s:
            return m


def Q(n, v):
    return N.Q0(v, rel=False) if n == 0 else N.Qn(v, n)


for n in (3, 4):
    good = tot = nonzero = 0
    kap = {}
    for it in range(NW):
        Y = random.choice([n + 1, n + 2, n + 2, n + 3])
        v = {rand_word(Y, random.choice([0, 0, 1])): F(1)}
        terms = {a: Q(a, Q(n - a, v)) for a in range(n + 1)}
        edge = add(terms[0], terms[n])
        mid = add(*[terms[a] for a in range(1, n)])
        s = add(edge, mid)
        tot += 1
        good += (not s)
        nonzero += bool(edge)
        for k in set(edge) | set(mid):
            a, b = edge.get(k, 0), mid.get(k, 0)
            if a:
                kap[-b / a] = kap.get(-b / a, 0) + 1
    report("sum_{a+b=%d} Q~_a Q~_b = 0" % n, good == tot, "(%d/%d words; Q~_0Q~_%d + Q~_%dQ~_0 != 0 on %d)" % (good, tot, n, n, nonzero))
    report("kappa_%d forced = 1 in kappa(Q~_0Q~_%d + Q~_%dQ~_0) + sum_{0<a<%d} Q~_aQ~_{%d-a} = 0" % (n, n, n, n, n),
           list(kap) == [1], str(dict(kap)))
eq = cnt = 0
for it in range(NW // 2):
    v = {rand_word(random.choice([4, 5, 6]), 1): F(1)}
    for n in (3, 4):
        for d in (N.D_E, N.D_F, N.D_12, N.D_23, N.D_21, N.D_32, N.D_R, N.D_RL) + N.D_TOT:
            cnt += 1
            eq += not add(Q(n, N.apply(d, v)), {k: -x for k, x in N.apply(d, Q(n, v)).items()})
report("[Q~_n, D] = 0 for n = 3, 4 (gauge, SU(3), SU(2)_R, total derivatives)", eq == cnt, "(%d/%d)" % (eq, cnt))
print("all checks:", ok_all, " wall %.1f s" % (time.time() - t0))
sys.exit(0 if ok_all else 1)
