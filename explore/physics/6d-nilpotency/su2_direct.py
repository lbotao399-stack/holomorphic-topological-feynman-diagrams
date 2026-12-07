"""All 44 compositions of (Q^2)_{hbar^4} on the su(2) functional of matrix_cycle/su2_soft.py, general engine, mod p.

O = b(T1) b(T3) d1 b(T3) d2 b(T3) d3 c(T3); outputs: constant ghost T3, then six ghosts with the first six
momenta of order_five.momenta and colours T1,T3,T3,T3,T3,T3.  Basis [T1,T2]=T3 cyclic, Kronecker metric.
Usage: python su2_direct.py [--only a|b,...] [--chunk k] [--prime p] [--variant soft|moving]
  variant moving: the constant ghost gets the seventh momentum (no zero-source vertex).
"""
import sys, time, random, argparse, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--only', default='')
ap.add_argument('--chunk', type=int, default=4)
ap.add_argument('--prime', type=int, default=0)
ap.add_argument('--variant', default='soft')
ap.add_argument('--mode', default='joint')
args = ap.parse_args()

import kern
if args.prime:
    kern.set_prime(args.prime)
import comp
from comp import Op, Functionals, evaluate, su2, check_lie
from kern import all_graphs, modq, ratrec

P = kern.P
dim, f = su2()
check_lie(f)
e = np.eye(3, dtype=np.int64)
Otypes = ['b', 'b', 'b', 'b', 'c']
O = tuple((('O', k), t) for k, t in enumerate(Otypes))
O_cols = {('O', 0): e[0], ('O', 1): e[2], ('O', 2): e[2], ('O', 3): e[2], ('O', 4): e[2]}
jets = {('O', 2): (0,), ('O', 3): (1,), ('O', 4): (2,)}
mom = [(j % 3 - 1, (3 * j + 2) % 7 - 3, (j * j + 1) % 11 - 5) for j in range(8)]
func = Functionals(['c'] * 7, dim, 1, random.Random(0))
func.A[0] = np.array([e[2], e[0], e[2], e[2], e[2], e[2], e[2]])
func.Af = func.A.astype(np.float64)
u0 = (0, 0, 0) if args.variant == 'soft' else mom[6]
func.u[0] = np.array([u0] + mom[:6], dtype=np.int64)
seen = {}
for i in range(7):
    func.mcls[0, i] = seen.setdefault(tuple(func.u[0, i]), len(seen))
print('su(2) order 4, variant %s, P = %d, mode %s, chunk %d' % (args.variant, P, args.mode, args.chunk), flush=True)
G = {m: all_graphs(m) for m in range(1, 5)}
E = {}
T0 = time.time()
for a in range(0, 5):
    b = 4 - a
    for ga in ([None] if a == 0 else G[a]):
        for gb in ([None] if b == 0 else G[b]):
            ka = 'Q0' if ga is None else ga.name
            kb = 'Q0' if gb is None else gb.name
            if args.only and '%s|%s' % (ka, kb) not in args.only.split(','):
                continue
            st = {}
            val = evaluate(Op(gb, 'i'), Op(ga, 'o'), O, O_cols, func, f, jets=jets, mode=args.mode,
                           chunk=args.chunk, stats=st)
            E[(ka, kb)] = int(val[0])
            print('  %s|%s: %d  (histories %d, keys %d, %.0fs)' % (ka, kb, int(val[0]), st['hist'], st['keys'],
                                                               st['ttot']), flush=True)
kap = {'Q0': 1}
for m in G:
    for g in G[m]:
        kap[g.name] = modq(g.kappa)
by = {}
for (ka, kb), v in E.items():
    la = 0 if ka == 'Q0' else int(ka[1])
    by[la] = (by.get(la, 0) + kap[ka] * kap[kb] % P * v) % P
print('weighted sums by outer loop order:', {k: (v, str(ratrec(v))) for k, v in sorted(by.items())})
print('residual (all evaluated):', sum(by.values()) % P)
print('total time %.0fs' % (time.time() - T0))
