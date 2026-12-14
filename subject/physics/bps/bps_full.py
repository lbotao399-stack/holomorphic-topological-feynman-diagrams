"""Closed completion O = O_0 + hbar O_1 + ... + hbar^4 O_4 of the SU(2) class O_0, exact over Q, G-singlets.
O~_n in X_n:  X_1 = S6 = (3,3,3;1,1)_6, X_2 = T5 = (2,2,2;2,2)_5, X_3 = V4 = (1,1,1;3,3)_4, X_4 = W3 = (0,0,0;4,4)_3.
Joint linear system (order m = 1..4, values in Y_m = S7, T6, V5, W4):
   sum_{a=0}^{m-1} Q~_a O~_{m-a} = -Q~_m O_0.
Orders m >= 5 vanish identically (deg_theta Q~_a O~_b = 12 - 3(a+b) < 0)."""
import time
from fractions import Fraction as F

import n4su2 as N

T0 = time.time()


def log(*a):
    print(*a, flush=True)


def stamp(s):
    log("[%7.1f s] %s" % (time.time() - T0, s))


def add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            N.padd(out, k, v)
    return out


def Q(a, v):
    return N.Q0(v) if a == 0 else N.Qn(v, a)


O0 = N.build_O0()
stamp("O_0: %d monomials" % len(O0))
RHS = {m: Q(m, O0) for m in (1, 2, 3, 4)}
log("  |Q~_m O_0|, m = 1..4: %s terms" % [len(RHS[m]) for m in (1, 2, 3, 4)])

SRC = {1: ((3, 3, 3), 1, 1, 6), 2: ((2, 2, 2), 2, 2, 5), 3: ((1, 1, 1), 3, 3, 4), 4: ((0, 0, 0), 4, 4, 3)}
TGT = {1: ((3, 3, 3), 1, 1, 7), 2: ((2, 2, 2), 2, 2, 6), 3: ((1, 1, 1), 3, 3, 5), 4: ((0, 0, 0), 4, 4, 4)}
X = {}
for n in (1, 2, 3, 4):
    X[n] = N.GBasis(*SRC[n])
stamp("source singlet dims X_1..X_4: %s" % [X[n].dim for n in (1, 2, 3, 4)])
off_x = {}
o = 0
for n in (1, 2, 3, 4):
    off_x[n] = o
    o += X[n].dim
NX = o
COLS = [dict() for _ in range(NX)]       # global columns
RHSV = {}
off_y = {}
o = 0
for m in (1, 2, 3, 4):
    Ym = N.GBasis(*TGT[m])
    off_y[m] = o
    for n in range(1, m + 1):            # O~_n contributes Q~_{m-n} O~_n
        a = m - n
        for j, v in enumerate(X[n].vecs):
            c = Ym.coords(Q(a, v))
            for i, x in c.items():
                COLS[off_x[n] + j][o + i] = x
        N.clear_caches()
    for i, x in Ym.coords(RHS[m]).items():
        RHSV[o + i] = -x
    stamp("order %d: target %s singlets %d; Q~_0 rank %d" %
          (m, TGT[m], Ym.dim, N.rank_cols([{i - o: x for i, x in COLS[off_x[m] + j].items()} for j in range(X[m].dim)], Ym.dim)))
    o += Ym.dim
    del Ym
NY = o
sol = N.solve(COLS, RHSV, NY)
log("  joint system: %d unknowns, %d equations, solvable: %s" % (NX, NY, sol is not None))
# order-by-order solvability (truncations)
for mmax in (1, 2, 3, 4):
    lim = off_y[mmax + 1] if mmax < 4 else NY
    cols = [{i: x for i, x in c.items() if i < lim} for c in COLS]
    rhs = {i: x for i, x in RHSV.items() if i < lim}
    log("  orders 1..%d solvable: %s" % (mmax, N.solve(cols, rhs, lim) is not None))
if sol is not None:
    On = {}
    for n in (1, 2, 3, 4):
        co = {j - off_x[n]: x for j, x in sol.items() if off_x[n] <= j < off_x[n] + X[n].dim}
        On[n] = X[n].vec(co)
    On[0] = O0
    stamp("O~_1..O~_4: %s monomials" % [len(On[n]) for n in (1, 2, 3, 4)])
    for n in (1, 2, 3, 4):
        del X[n].vecs
    N.clear_caches()
    for m in range(0, 9):
        terms = [Q(a, On[m - a]) for a in range(0, 5) if 0 <= m - a <= 4]
        e = add(*terms)
        log("  [chk] order hbar^%d: sum_a Q~_a O~_{%d-a} = 0 (polynomial identity): %s" % (m, m, not e))
        N.clear_caches()
    log("  O~_4 = %s" % sorted(On[4].items()))
stamp("done")
