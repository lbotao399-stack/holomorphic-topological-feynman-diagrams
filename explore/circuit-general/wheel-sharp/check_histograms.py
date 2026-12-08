"""[chk] all convergent integer wheel monomials at q=3: histogram set and prefactor.
Claim: the histograms of W_n at q=3 are exactly {(n)} (n>=4) and the unordered pairs (x,y) with
1<=x,y<=n, x+y>=max(n+1,4); the factorial prefactor prod (b_i-1)! d_i! is 1.
Also: the referee's star-triangle lift W_{n-1} -> W_n (rim edge of power 2 with both spokes 1
 -> new rim vertex) preserves the histogram (so it carries no information beyond Phi)."""
import os, sys, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'cores'))
import wheel
from phi import T

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
q = 3
t0 = time.time()
for n in range(3, NMAX + 1):
    hs = set(); cnt = 0; lifts = 0; liftbad = 0
    for rim in itertools.product((1, 2), repeat=n):
        k = rim.count(2)
        if n + k <= q:
            continue
        ones = k                      # sum spokes = 3n - n - k = 2n - k  => exactly k spokes equal 1
        for pos in itertools.combinations(range(n), ones):
            sp = [2] * n
            for p in pos:
                sp[p] = 1
            try:
                h, f = wheel.indices(sp, rim, q)
            except ValueError:
                continue
            assert f == 1
            cnt += 1; hs.add(h)
            # lift at every rim edge i of power 2 whose endpoints i,i+1 have spoke 1
            for i in range(n):
                j = (i + 1) % n
                if rim[i] == 2 and sp[i] == 1 and sp[j] == 1:
                    nsp = sp[:i + 1] + [1] + sp[i + 1:]
                    nsp[i] = 2; nsp[i + 2 if i + 2 < len(nsp) else (i + 2) % len(nsp)] = 2
                    nrim = list(rim[:i]) + [1, 1] + list(rim[i + 1:])
                    try:
                        h2, f2 = wheel.indices(nsp, nrim, q)
                    except ValueError:
                        liftbad += 1; continue
                    lifts += 1; liftbad += (h2 != h) or (f2 != 1)
    pred = {tuple(h) if h[1] else (h[0],) for h in T(n)}
    pred = {min(h, h[::-1]) for h in pred}
    if n >= 4:
        pred.add((n,))
    print('n=%2d convergent monomials %8d  histograms %3d  predicted %3d  equal %s | lifts %d histogram-changing %d  (%.1fs)'
          % (n, cnt, len(hs), len(pred), hs == pred, lifts, liftbad, time.time() - t0), flush=True)
