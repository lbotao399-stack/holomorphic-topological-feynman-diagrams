"""Q3, formal sl_N (N = 9, 12): which trace numbers reach which H^8 classes.
Trace-product cochains R_pi = alt([0123][4567] T_pi), pi fixed-point-free on 8 letters; orbit representatives
under S_4 x S_4 (letters 0..3 | 4..7) and the block swap = multisets of oriented cyclic L/R words.
For each number of traces c (cycles of pi) the span of {[R_pi]} in H^8 = span(kkkk, t44, Q2323, Q523) mod B.
Then: is [o'] (and the SU(N) residual after the physical T5) in the span of <= 2-trace classes?"""
import sys
import itertools
import numpy as np
from d8_lib import Log, H, PRIMES, np_rank_mod, np_solve_mod, tc, c7_generators, theta_cochain, trace_cochain, \
    REPS, brackets, rr

log = Log(__file__)


def invariant(pi):
    cyc = tc.cycles(pi)
    words = []
    for c in cyc:
        w = ''.join('L' if a < 4 else 'R' for a in c)
        words.append(min(w[i:] + w[:i] for i in range(len(w))))
    a = tuple(sorted(words))
    sw = tuple(sorted(min(x[i:] + x[:i] for i in range(len(x))) for x in
                      (''.join('R' if ch == 'L' else 'L' for ch in w) for w in words)))
    return min(a, sw)


reps = {}
for pi in itertools.permutations(range(8)):
    if any(pi[i] == i for i in range(8)):
        continue
    k = invariant(pi)
    if k not in reps:
        reps[k] = pi
log('orbit representatives (fpf, up to S4 x S4 x Z2):', len(reps))
rng = np.random.default_rng(5)
plan8 = tc.DiffPlan(7, H, 90, rng)
gens = c7_generators()
BASIS = ['kkkk', 't44', 'Q2323', 'Q523']
for N in [int(a) for a in sys.argv[1:]] or [9, 12]:
    res = {}
    for p in PRIMES[:2]:
        coords = lambda om: tc.coordinates(om, plan8.pts, plan8.tabs, p)
        B = np.stack([plan8.apply(g, p) for g in gens])
        rB = np_rank_mod(B, p)
        v = {k: coords(trace_cochain(s)) for k, s in REPS.items()}
        bs = brackets(N, True)
        v['Q55'], v['Q2323'] = coords(bs['Q55']), coords(bs['Q2323'])
        v['Q523'] = (coords(bs['Qmix']) - v['Q55'] - v['Q2323']) % p
        v['o'] = coords(theta_cochain(N))
        A = np.vstack([v[k][None] for k in BASIS] + [B]).T
        cls = {}
        for key, pi in reps.items():
            vec = coords(trace_cochain(pi))
            ok, x, _ = np_solve_mod(A, vec, p)
            cls[key] = (len(tc.cycles(pi)), [int(a) for a in x[:4]] if ok else None)
        res[p] = (rB, cls, v, A)
    rB, c0, v0, A0 = res[PRIMES[0]]
    c1 = res[PRIMES[1]][1]
    log('N = %d: rank B = %d' % (N, rB))
    bad = [k for k in c0 if c0[k][1] is None]
    log('   representatives not in span(basis) + B:', len(bad))
    by_c = {}
    for k in c0:
        nc = c0[k][0]
        by_c.setdefault(nc, []).append(k)
    for nc in sorted(by_c):
        M = np.array([c0[k][1] for k in by_c[nc] if c0[k][1] is not None], dtype=np.int64)
        rk = np_rank_mod(M, PRIMES[0]) if len(M) else 0
        nz = [k for k in by_c[nc] if c0[k][1] is not None and any(c0[k][1])]
        log('   %d trace(s): %d orbits, %d non-exact, rank of classes = %d' % (nc, len(by_c[nc]), len(nz), rk))
        for k in nz:
            log('      %s : [R] = %s' % ('|'.join(k), rr(c0[k][1], c1[k][1])))
    # span of <= 2 traces
    M2 = np.array([c0[k][1] for k in c0 if c0[k][0] <= 2 and c0[k][1] is not None], dtype=np.int64)
    p = PRIMES[0]
    r2 = np_rank_mod(M2, p)
    log('   span of <= 2-trace classes: rank %d; contains e_kkkk: %s, e_t44: %s, e_Q2323: %s, e_Q523: %s'
        % (r2, *[np_rank_mod(np.vstack([M2, np.eye(4, dtype=np.int64)[i][None]]), p) == r2 for i in range(4)]))
    M3 = np.array([c0[k][1] for k in c0 if c0[k][0] <= 3 and c0[k][1] is not None], dtype=np.int64)
    r3 = np_rank_mod(M3, p)
    log('   span of <= 3-trace classes: rank %d; contains e_kkkk: %s' %
        (r3, np_rank_mod(np.vstack([M3, np.eye(4, dtype=np.int64)[0][None]]), p) == r3))
log.close()
