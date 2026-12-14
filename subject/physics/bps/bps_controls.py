"""Controls at level 2(E+J_L) = 24 (the level of O_0), G-singlets, exact over Q.
(a) Konishi: Q~_0 K != 0 for K = gamma^I . beta_I (lifted at E_0, i.e. absent from every E_r, r >= 1).
(b) graviton classes H(Q~_0) on S6 = (3,3,3;1,1)_6: d_1 -> T6 = (2,2,2;2,2)_6 and d_2 -> V5 = (1,1,1;3,3)_5 vanish;
    d_1 : H(T5) -> H(V5) vanishes.
Census (companion data N4_SU2_nongraviton_blocks.csv): at level 24 the only non-graviton block is (4,4,4;0,0)_7 (O_0)."""
import time
from fractions import Fraction as F

import n4su2 as N

T0 = time.time()


def log(*a):
    print(*a, flush=True)


def stamp(s):
    log("[%7.1f s] %s" % (time.time() - T0, s))


def classes(n, Z, B):
    reps, cur = [], list(B)
    r0 = N.rank_cols(cur, n)
    for z in Z:
        r1 = N.rank_cols(cur + [z], n)
        if r1 > r0:
            reps.append(z)
            cur.append(z)
            r0 = r1
    return reps


def padd_all(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            N.padd(out, k, v)
    return out


# (a) Konishi
K = {}
for I, (J1, J2, s) in {1: (1, 6, -1), 2: (2, 5, 1), 3: (4, 3, -1)}.items():
    for A in range(3):
        for B in range(3):
            if N.G[A][B]:
                sg, key = N.ksort((N.lid(J1, 0, 0, A), N.lid(J2, 0, 0, B)))
                N.padd(K, key, s * sg * N.G[A][B])
QK = N.Q0(K)
W3 = {}
for a in range(3):
    for b in range(3):
        for c in range(3):
            t = N.CL[a][b][c]
            if t:
                sg, key = N.ksort((N.lid(1, 0, 0, a), N.lid(2, 0, 0, b), N.lid(4, 0, 0, c)))
                N.padd(W3, key, t * sg)
ratio = {F(QK[k]) / W3[k] for k in W3} if set(QK) == set(W3) else None
log("(a) K = sum_I gamma^I . beta_I in (1,1,1;0,0)_2:  Q~_0 K = %s * c_ABC gamma^1A gamma^2B gamma^3C  (nonzero: %s)" %
    (ratio, bool(QK)))
log("    Q~_1 K = 2 g_DE (d x^D_0)(d x^E_0) [bps_nilp.log];  K not Q~_0-closed => K absent from E_1, ..., E_inf")

# (b) S-sectors
S5 = N.GBasis((3, 3, 3), 1, 1, 5)
S6 = N.GBasis((3, 3, 3), 1, 1, 6)
S7 = N.GBasis((3, 3, 3), 1, 1, 7)
M0_S56 = N.matrix(N.Q0, S5, S6)
M0_S67 = N.matrix(N.Q0, S6, S7)
ZS6 = N.kernel_cols(M0_S67)
reps = classes(S6.dim, ZS6, M0_S56)
stamp("S5, S6, S7 singlets %d %d %d; dim H(Q~_0)|S6 = %d" % (S5.dim, S6.dim, S7.dim, len(reps)))
Z = [S6.vec(r) for r in reps]
del S5, S6, S7
N.clear_caches()
P1 = [N.Qn(z, 1) for z in Z]
P2 = [N.Qn(z, 2) for z in Z]
N.clear_caches()
T5 = N.GBasis((2, 2, 2), 2, 2, 5)
T6 = N.GBasis((2, 2, 2), 2, 2, 6)
M0_T56 = N.matrix(N.Q0, T5, T6)
ZT5 = N.kernel_cols(M0_T56)
stamp("T5, T6 singlets %d %d; dim ker Q~_0|T5 = %d" % (T5.dim, T6.dim, len(ZT5)))
O1 = []
for i, p in enumerate(P1):
    c = T6.coords(p)
    y = N.solve(M0_T56, {k: -v for k, v in c.items()}, T6.dim)
    log("  graviton z_%d in H(S6): d_1 z = 0: %s" % (i, y is not None))
    O1.append(T5.vec(y) if y is not None else None)
KT5 = [T5.vec(k) for k in ZT5]
del T5, T6
N.clear_caches()
Q1KT5 = [N.Qn(k, 1) for k in KT5]
del KT5
N.clear_caches()
W = []
for i, (z, o1, p2) in enumerate(zip(Z, O1, P2)):
    if o1 is None:
        continue
    w = padd_all(p2, N.Qn(o1, 1))
    log("  graviton z_%d: Q~_0(Q~_2 z + Q~_1 O~_1) = 0 (polynomial): %s" % (i, not N.Q0(w)))
    W.append(w)
N.clear_caches()
V4 = N.GBasis((1, 1, 1), 3, 3, 4)
V5 = N.GBasis((1, 1, 1), 3, 3, 5)
stamp("V4, V5 = (1,1,1;3,3)_{4,5} singlets %d %d" % (V4.dim, V5.dim))
M0_V45 = N.matrix(N.Q0, V4, V5)
r0 = N.rank_cols(M0_V45, V5.dim)
Ccols = [V5.coords(q) for q in Q1KT5]
U = list(M0_V45) + Ccols
rU = N.rank_cols(U, V5.dim)
log("  rank Q~_0: V4 -> V5 = %d;  rank d_1 : H(T5) -> H(V5) = %d  (graviton control: expected 0)" % (r0, rU - r0))
Wc = [V5.coords(w) for w in W]
rUW = N.rank_cols(U + Wc, V5.dim)
log("  rank d_2 : {d_1 = 0} in H(S6) -> E_2 at V5 = %d  (graviton control: expected 0)" % (rUW - rU))
for i, wc in enumerate(Wc):
    log("  graviton z_%d: d_2 z = 0: %s;  Q~_2 z in Q~_0(V4): %s" %
        (i, N.solve(U, wc, V5.dim) is not None, N.solve(M0_V45, V5.coords(P2[i]), V5.dim) is not None))
stamp("done")
