"""Dimensions of the sectors (theta;n+,n-)_Y at level 2 Theta + 3(n+ + n-) = 24 by generating functions
(states pruned at level > 24; no basis construction):
colour-weight-0 monomials, SU(2)_gauge invariants (wt0 - wt1), G = SU(2)_gauge x SU(3) x SU(2)_R invariants
(Weyl character formula: alternating sum over the Weyl orbit of rho, as shifts of the highest weight)."""
import time
from collections import defaultdict

TMAX, NMAX, YMAX, LEVEL = 6, 5, 8, 24
t0 = time.time()


def th(J):
    return ((J >> 0) & 1, (J >> 1) & 1, (J >> 2) & 1)


def par(J):
    return (1 + bin(J).count('1')) % 2


# letters x^col_{J,(p,q)}; state (t1,t2,t3,P,Q,Y,colour weight)
poly = defaultdict(int)
poly[(0, 0, 0, 0, 0, 0, 0)] = 1
for J in range(8):
    tj = th(J)
    for p in range(NMAX + 1):
        for q in range(NMAX + 1):
            if J == 0 and p + q == 0:
                continue                      # undifferentiated c excluded (relative complex)
            for w in (-1, 0, 1):
                new = defaultdict(int)
                maxk = 1 if par(J) else YMAX
                for key, c in poly.items():
                    t1, t2, t3, pp, qq, Y, wt = key
                    for k in range(maxk + 1):
                        nk = (t1 + k * tj[0], t2 + k * tj[1], t3 + k * tj[2], pp + k * p, qq + k * q, Y + k, wt + k * w)
                        if (max(nk[:3]) > TMAX or nk[3] > NMAX or nk[4] > NMAX or nk[5] > YMAX or
                                2 * (nk[0] + nk[1] + nk[2]) + 3 * (nk[3] + nk[4]) > LEVEL):
                            break
                        new[nk] += c
                poly = new


def ginv(t, a, b, Y):
    if min(t) < 0 or a < 0 or b < 0:
        return 0
    return poly.get((t[0], t[1], t[2], a, b, Y, 0), 0) - poly.get((t[0], t[1], t[2], a, b, Y, 1), 0)


SH3 = [((0, 0, 0), 1), ((1, -1, 0), -1), ((0, 1, -1), -1), ((2, 0, -2), -1), ((1, 1, -2), 1), ((2, -1, -1), 1)]
SH2 = [((0, 0), 1), ((1, -1), -1)]
print("sector (theta;n+,n-)_Y        level  colour-wt0  SU(2)-inv  G-inv")
for s in [(4, 4, 4, 0, 0, 6), (4, 4, 4, 0, 0, 7), (4, 4, 4, 0, 0, 8), (3, 3, 3, 1, 1, 5), (3, 3, 3, 1, 1, 6),
          (3, 3, 3, 1, 1, 7), (2, 2, 2, 2, 2, 5), (2, 2, 2, 2, 2, 6), (2, 2, 2, 2, 2, 7), (1, 1, 1, 3, 3, 4),
          (1, 1, 1, 3, 3, 5), (1, 1, 1, 3, 3, 6), (0, 0, 0, 4, 4, 3), (0, 0, 0, 4, 4, 4)]:
    k1, k2, k3, a, b, Y = s
    assert max(k1, k2, k3) + 2 <= TMAX and a + 1 <= NMAX
    tot = 0
    for (d3, e3) in SH3:
        for (d2, e2) in SH2:
            tot += e3 * e2 * ginv((k1 + d3[0], k2 + d3[1], k3 + d3[2]), a + d2[0], b + d2[1], Y)
    w0 = poly.get((k1, k2, k3, a, b, Y, 0), 0)
    print("(%d,%d,%d;%d,%d)_%d %18d %11d %10d %6d" % (k1, k2, k3, a, b, Y, 2 * (k1 + k2 + k3) + 3 * (a + b), w0,
                                                    ginv((k1, k2, k3), a, b, Y), tot), flush=True)
print("wall %.1f s" % (time.time() - t0))
