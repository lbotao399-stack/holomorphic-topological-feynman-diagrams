"""Wheels at the pole level q=3: exact rank of P_3(W_n), n=3..NMAX, and the star-triangle lift
  W_n (rim vertex i: spoke 1, rims 1,1; neighbouring spokes 2,2)  ->  W_{n-1} (spokes 1,1; new rim 2)
checked as an exact equality of values, and the rank of the liftable W_{n-1} configurations.
usage: python3 wheels_q3.py NMAX"""
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spans as S  # noqa: E402
import wheel       # noqa: E402
import gutil       # noqa: E402

q = 3
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 9


def val(sp, rim):
    out = {}
    for w, c in wheel.integrate(sp, rim, q).items():
        out['1' if w == 0 else 'z%d' % w] = c
    return out


def configs(n):
    for a in gutil.compositions(n * q, 2 * n, 1, q - 1):
        sp, rim = a[:n], a[n:]
        try:
            wheel.indices(sp, rim, q)
        except ValueError:
            continue
        yield sp, rim


for n in range(3, NMAX + 1):
    labels = ['1'] + ['z%d' % (2 * j - 1) for j in range(2, n)]
    Sp = S.Span(labels)
    Lift = S.Span(labels)
    cnt = 0
    ok = bad = 0
    for sp, rim in configs(n):
        cnt += 1
        v = val(sp, rim)
        Sp.add(v, (sp, rim))
        # liftable as a W_n configuration (n-1 >= 3 after lift)
        if any(rim[i] == 2 and sp[i] == 1 and sp[(i + 1) % n] == 1 for i in range(n)):
            Lift.add(v, (sp, rim))
        if n >= 4:
            for i in range(n):
                if sp[i] == 1 and rim[i - 1] == 1 and rim[i] == 1 and sp[i - 1] == 2 and sp[(i + 1) % n] == 2:
                    nsp = list(sp)
                    nrim = list(rim)
                    nsp[i - 1] = 1
                    nsp[(i + 1) % n] = 1
                    nrim[i - 1] = 2
                    del nsp[i]
                    del nrim[i]
                    if val(tuple(nsp), tuple(nrim)) == v:
                        ok += 1
                    else:
                        bad += 1
    print('n=%d q=3 convergent=%d rank=%d (expected n-1=%d) maxweight=%s | liftable-config rank=%d | '
          'star-triangle W_n->W_{n-1} equalities ok=%d bad=%d' % (
              n, cnt, Sp.rank, n - 1, Sp.maxweight(), Lift.rank, ok, bad), flush=True)
