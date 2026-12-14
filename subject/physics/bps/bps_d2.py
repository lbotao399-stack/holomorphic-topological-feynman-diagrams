"""d_1 and d_2 of the spectral sequence of Q = sum_n hbar^n Q_n (LLC) on the SU(2) N=4 class O_0, sector (4,4,4;0,0)_7,
exact over Q, on G = SU(2)_gauge x SU(3) x SU(2)_R singlets (an equivariant direct summand: Q_n commute with G).

Q~_n (n4su2.py), Q_n = (i/2)(-i/(32 pi^2))^n Q~_n; O_n = (-i/(32 pi^2))^n O~_n turns the physical equations into
  Q~_0 O~_1 = -Q~_1 O_0,   Q~_0 O~_2 = -Q~_1 O~_1 - Q~_2 O_0.
Sectors (theta; n+, n-)_Y:  O_0 in (4,4,4;0,0)_7,  O_1 in S6 = (3,3,3;1,1)_6,  Q_1 O_0 in S7,
                           O_2 in T5 = (2,2,2;2,2)_5,  Q_2 O_0, Q_1 O_1 in T6.
d_2[z] = 0  <=>  Q_2 z + Q_1 O_1 in Q_0(T5) + Q_1(ker Q_0|S6)."""
import sys
import time
from fractions import Fraction as F

import n4su2 as N

T0 = time.time()


def log(*a):
    print(*a, flush=True)


def stamp(s):
    log("[%7.1f s] %s" % (time.time() - T0, s))


def poly_add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            N.padd(out, k, v)
    return out


def scal(c, p):
    return {k: c * v for k, v in p.items()}


def classes(Zcols_src_dim, Z, Bcols):
    """complement of span(B) inside span(Z) (coordinate dicts): returns list of representatives."""
    reps = []
    cur = list(Bcols)
    r0 = N.rank_cols(cur, Zcols_src_dim)
    for z in Z:
        r1 = N.rank_cols(cur + [z], Zcols_src_dim)
        if r1 > r0:
            reps.append(z)
            cur.append(z)
            r0 = r1
    return reps


stamp("start")
O0 = N.build_O0()
log("O_0: %d monomials (normalized: smallest |coefficient| = 1)" % len(O0))
for name, D in (("gauge e", N.D_E), ("SU(3) E_12", N.D_12), ("SU(3) E_23", N.D_23), ("SU(2)_R", N.D_R)):
    log("  [chk] %s O_0 = 0: %s" % (name, not N.apply(D, O0)))
log("  [chk] Q~_0 O_0 = 0 (relative): %s;  (with undifferentiated c kept): %s" % (not N.Q0(O0), not N.Q0(O0, rel=False)))

# ------------------------------------------------------------------ (4,4,4;0,0)_{6,7,8}
A6 = N.GBasis((4, 4, 4), 0, 0, 6)
A7 = N.GBasis((4, 4, 4), 0, 0, 7)
A8 = N.GBasis((4, 4, 4), 0, 0, 8)
stamp("G-singlet dims (4,4,4;0,0)_{6,7,8}: %d %d %d" % (A6.dim, A7.dim, A8.dim))
M0_A67 = N.matrix(N.Q0, A6, A7)
M0_A78 = N.matrix(N.Q0, A7, A8)
log("  [chk] Q~_0^2 = 0 on (4,4,4;0,0)_6 -> _8: %s" % all(not N.apply_cols(M0_A78, c) for c in M0_A67))
Z7 = N.kernel_cols(M0_A78)
rB7 = N.rank_cols(M0_A67, A7.dim)
H7 = classes(A7.dim, Z7, M0_A67)
log("  rank Q~_0: _6->_7 = %d, _7->_8 = %d;  dim ker = %d;  dim H(Q~_0) on (4,4,4;0,0)_7 singlets = %d" %
    (rB7, N.rank_cols(M0_A78, A8.dim), len(Z7), len(H7)))
o0 = A7.coords(O0)
log("  [chk] O_0 in ker: %s;  O_0 not in im Q~_0: %s" %
    (not N.apply_cols(M0_A78, o0), N.solve(M0_A67, o0, A7.dim) is None))
# class basis with O_0 first
reps = classes(A7.dim, [o0] + Z7, M0_A67)
assert reps[0] is o0
log("  class representatives at (4,4,4;0,0)_7: O_0 + %d further" % (len(reps) - 1))
REP = [A7.vec(r) for r in reps]
P1 = [N.Qn(v, 1) for v in REP]
P2 = [N.Qn(v, 2) for v in REP]
log("  |Q~_1 z| = %s terms;  |Q~_2 z| = %s terms" % ([len(p) for p in P1], [len(p) for p in P2]))
log("  Q~_2 O_0 != 0: %s" % bool(P2[0]))
del A6, A8, M0_A67, M0_A78
N.clear_caches()

# ------------------------------------------------------------------ S5, S6, S7
S5 = N.GBasis((3, 3, 3), 1, 1, 5)
S6 = N.GBasis((3, 3, 3), 1, 1, 6)
S7 = N.GBasis((3, 3, 3), 1, 1, 7)
stamp("G-singlet dims S5, S6, S7 = (3,3,3;1,1)_{5,6,7}: %d %d %d" % (S5.dim, S6.dim, S7.dim))
M0_S56 = N.matrix(N.Q0, S5, S6)
del S5
N.clear_caches()
M0_S67 = N.matrix(N.Q0, S6, S7)
stamp("Q~_0 matrices S5->S6, S6->S7 built")
log("  [chk] Q~_0^2 = 0 on S5 -> S7: %s" % all(not N.apply_cols(M0_S67, c) for c in M0_S56))
ZS6 = N.kernel_cols(M0_S67)
rS56 = N.rank_cols(M0_S56, S6.dim)
rS67 = N.rank_cols(M0_S67, S7.dim)
log("  rank Q~_0: S5->S6 = %d, S6->S7 = %d;  dim H(Q~_0) on S6 singlets = %d" % (rS56, rS67, len(ZS6) - rS56))
C1 = [S7.coords(p) for p in P1]
nS7 = S7.dim
del S7, P1
N.clear_caches()
X1 = []
for i, c in enumerate(C1):
    x = N.solve(M0_S67, {k: -v for k, v in c.items()}, nS7)
    X1.append(x)
    log("  d_1[z_%d] = 0 (Q~_1 z in Q~_0(S6)): %s%s" % (i, x is not None, "   (z_0 = O_0)" if i == 0 else ""))

# ------------------------------------------------------------------ T5, T6, T7
T6 = N.GBasis((2, 2, 2), 2, 2, 6)
stamp("G-singlet dim T6 = (2,2,2;2,2)_6: %d" % T6.dim)
M1_S6T6 = N.matrix(lambda v: N.Qn(v, 1), S6, T6)
stamp("Q~_1 matrix S6 -> T6 built")
C2 = [T6.coords(p) for p in P2]
del P2
N.clear_caches()
T5 = N.GBasis((2, 2, 2), 2, 2, 5)
stamp("G-singlet dim T5 = (2,2,2;2,2)_5: %d" % T5.dim)
M0_T56 = N.matrix(N.Q0, T5, T6)
del T5
N.clear_caches()
stamp("Q~_0 matrix T5 -> T6 built")
T7 = N.GBasis((2, 2, 2), 2, 2, 7)
M0_T67 = N.matrix(N.Q0, T6, T7)
nT7 = T7.dim
stamp("G-singlet dim T7 = %d; Q~_0 matrix T6 -> T7 built" % nT7)
del T7
N.clear_caches()
log("  [chk] Q~_0^2 = 0 on T5 -> T7: %s" % all(not N.apply_cols(M0_T67, c) for c in M0_T56))
ZT6 = N.kernel_cols(M0_T67)
rT56 = N.rank_cols(M0_T56, T6.dim)
log("  rank Q~_0: T5->T6 = %d, T6->T7 = %d;  dim H(Q~_0) on T6 singlets = %d" %
    (rT56, N.rank_cols(M0_T67, nT7), len(ZT6) - rT56))
# d_1 on H(S6): Q~_1 ker Q~_0|S6 modulo Q~_0(T5)
d1S6 = [N.apply_cols(M1_S6T6, z) for z in ZS6]
log("  [chk] Q~_1(ker Q~_0|S6) is Q~_0-closed (T6 -> T7): %s" % all(not N.apply_cols(M0_T67, w) for w in d1S6))
r_U0 = rT56
U = list(M0_T56) + d1S6
r_U = N.rank_cols(U, T6.dim)
log("  rank d_1 : H(S6) -> H(T6) = %d  (graviton control: expected 0)" % (r_U - r_U0))

# ------------------------------------------------------------------ d_2
SOL = []
for i, (c2, x1) in enumerate(zip(C2, X1)):
    if x1 is None:
        log("  z_%d: d_1 != 0, d_2 undefined" % i)
        SOL.append(None)
        continue
    w = N.apply_cols(M1_S6T6, x1)
    tot = {}
    for k, v in list(c2.items()) + list(w.items()):
        N.padd(tot, k, v)
    closed = not N.apply_cols(M0_T67, tot)
    # solve sum_a y_a Q~_0(T5)_a + sum_b k_b Q~_1(ZS6)_b = -tot
    y = N.solve(U, {k: -v for k, v in tot.items()}, T6.dim)
    log("  z_%d%s: Q~_2 z + Q~_1 O~_1 is Q~_0-closed: %s;  d_2[z] = 0: %s" %
        (i, " (O_0)" if i == 0 else "", closed, y is not None))
    if i == 0:
        log("    Q~_2 O_0 in T6 coordinates: %d nonzero; Q~_2 O_0 in Q~_0(T5): %s; Q~_2 O_0 in Q~_0(T5) + Q~_1(ker Q~_0|S6): %s" %
            (len(c2), N.solve(M0_T56, c2, T6.dim) is not None, N.solve(U, c2, T6.dim) is not None))
        log("    Q~_1 O~_1 (particular O~_1) in Q~_0(T5): %s" % (N.solve(M0_T56, w, T6.dim) is not None))
    SOL.append((x1, y))

# ------------------------------------------------------------------ explicit completion O~_1, O~_2 and polynomial check
if SOL[0] is not None and SOL[0][1] is not None:
    x1, y = SOL[0]
    nT5 = len(M0_T56)
    yT5 = {a: v for a, v in y.items() if a < nT5}
    kS6 = {}
    for b, v in y.items():
        if b >= nT5:
            for j, u in ZS6[b - nT5].items():
                N.padd(kS6, j, v * u)
    x1full = dict(x1)
    for j, v in kS6.items():
        N.padd(x1full, j, v)
    O1 = S6.vec(x1full)
    del S6
    N.clear_caches()
    T5 = N.GBasis((2, 2, 2), 2, 2, 5)
    O2 = T5.vec(yT5)
    del T5
    stamp("O~_1: %d monomials (%d S6 coordinates);  O~_2: %d monomials (%d T5 coordinates)" %
          (len(O1), len(x1full), len(O2), len(yT5)))
    e1 = poly_add(N.Q0(O1), N.Qn(O0, 1))
    log("  [chk] polynomial identity Q~_0 O~_1 + Q~_1 O_0 = 0: %s" % (not e1))
    N.clear_caches()
    e2 = poly_add(N.Q0(O2), N.Qn(O1, 1), N.Qn(O0, 2))
    log("  [chk] polynomial identity Q~_0 O~_2 + Q~_1 O~_1 + Q~_2 O_0 = 0: %s" % (not e2))
    log("  coefficient data: O~_1 coefficients (denominators) %s" % sorted({v.denominator for v in O1.values()})[:12])
    log("                    O~_2 coefficients (denominators) %s" % sorted({v.denominator for v in O2.values()})[:12])
stamp("done")
