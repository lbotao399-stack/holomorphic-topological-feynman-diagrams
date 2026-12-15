"""Q2/Q3, formal sl_N (N = 9, 12, 15; trace basis faithful), 9d weight (2,2,2,2), H^8 basis
{kkkk, t44, Q2323, Q523} (cs-class h8_basis).  Classes mod B^8 = d(C^7_inv) of:
  o'      theta sum (o_2 = U' o'/(1024 pi^8))
  Q55s    1/2{j5,j5}, sl_N propagator (SU(N) stack, single-trace T5 = Sym tr X^5)
  Q55g    1/2{j5,j5}, gl_N propagator, sl_N external legs (U(N) stack: adds the u(1) exchange)
  D55     N (Q55g - Q55s) = u(1)-exchange cochain
  Q2323g, Q523g   gl_N versions of the double-trace brackets
  t4_22   alt([0123][4567] tr(0123) tr45 tr67),  x = alt([0123][4567] tr04 tr15 tr26 tr37)."""
import sys
import numpy as np
from d8_lib import Log, H, PRIMES, np_rank_mod, np_solve_mod, tc, cl, c7_generators, theta_cochain, trace_cochain, \
    REPS, brackets, rr

log = Log(__file__)
rng = np.random.default_rng(5)
plan8 = tc.DiffPlan(7, H, 90, rng)
gens = c7_generators()
NS = [int(a) for a in sys.argv[1:]] or [9, 12, 15]
BASIS = ['kkkk', 't44', 'Q2323', 'Q523']
for N in NS:
    res = {}
    for p in PRIMES[:2]:
        coords = lambda om: tc.coordinates(om, plan8.pts, plan8.tabs, p)
        B = np.stack([plan8.apply(g, p) for g in gens])
        rB = np_rank_mod(B, p)
        v = {k: coords(trace_cochain(s)) for k, s in REPS.items()}
        bs, bg = brackets(N, True), brackets(N, False)
        v['Q55s'], v['Q2323'] = coords(bs['Q55']), coords(bs['Q2323'])
        v['Q523'] = (coords(bs['Qmix']) - v['Q55s'] - v['Q2323']) % p
        v['Q55g'], v['Q2323g'] = coords(bg['Q55']), coords(bg['Q2323'])
        v['Q523g'] = (coords(bg['Qmix']) - v['Q55g'] - v['Q2323g']) % p
        v['D55'] = (N * (v['Q55g'] - v['Q55s'])) % p
        v['o'] = coords(theta_cochain(N))
        closed = {}
        plan9 = None
        A = np.vstack([v[k][None] for k in BASIS] + [B]).T
        rbase = np_rank_mod(A.T, p)
        out = {}
        for t in ['o', 'Q55s', 'Q55g', 'D55', 'Q2323g', 'Q523g', 't4_22', 'x']:
            ok, x, _ = np_solve_mod(A, v[t], p)
            out[t] = (ok, [int(a) for a in x[:len(BASIS)]] if ok else None)
        res[p] = (rB, rbase, out)
    (rB, rbase, o0), (rB1, rbase1, o1) = res[PRIMES[0]], res[PRIMES[1]]
    log('N = %d: rank B = %d, rank [B; kkkk,t44,Q2323,Q523] = %d (B + 4: %s; second prime same: %s)'
        % (N, rB, rbase, rbase == rB + 4, (rB, rbase) == (rB1, rbase1)))
    for t in o0:
        if o0[t][0] and o1[t][0]:
            log('   [%s] =' % t, ' + '.join('(%s) %s' % (c, b) for c, b in zip(rr(o0[t][1], o1[t][1]), BASIS)))
        else:
            log('   [%s] not in span(basis) + B' % t)
log.close()
