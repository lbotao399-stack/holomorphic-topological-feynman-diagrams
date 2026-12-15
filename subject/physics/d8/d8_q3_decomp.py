"""Q3, formal sl_N: [o'] in the trace-number basis
  R44 = alt([0123][4567] tr(0123) tr(4567))          (2 traces)
  V   = alt([0123][4567] tr(01) tr(23) tr(4567))      (3 traces, 2|2|4)
  U   = alt([0123][4567] tr(01) tr(234) tr(567))      (3 traces, 2|3|3, one mixed trace)
  K   = alt([0123][4567] tr01 tr23 tr45 tr67)         (4 traces)
Solve [o'] = al R44 + be V + ga U + de K mod B (two primes, CRT); same for the SU(N) residual
[o'] - x55 [Q55s] with x55 fixed by the R44 component, and for the gl_N brackets."""
import sys
import numpy as np
from d8_lib import Log, H, PRIMES, np_rank_mod, np_solve_mod, tc, c7_generators, theta_cochain, trace_cochain, \
    brackets, rr

log = Log(__file__)
SUCC = {'R44': (1, 2, 3, 0, 5, 6, 7, 4), 'V': (1, 0, 3, 2, 5, 6, 7, 4), 'U': (1, 0, 3, 4, 2, 6, 7, 5),
        'K': (1, 0, 3, 2, 5, 4, 7, 6)}
for k, s in SUCC.items():
    log('%-4s succ %s  cycles %s' % (k, s, tc.cycles(s)))
rng = np.random.default_rng(5)
plan8 = tc.DiffPlan(7, H, 90, rng)
gens = c7_generators()
NAMES = ['R44', 'V', 'U', 'K']
for N in [int(a) for a in sys.argv[1:]] or [9, 12, 15]:
    res = {}
    for p in PRIMES[:2]:
        coords = lambda om: tc.coordinates(om, plan8.pts, plan8.tabs, p)
        B = np.stack([plan8.apply(g, p) for g in gens])
        rB = np_rank_mod(B, p)
        v = {k: coords(trace_cochain(s)) for k, s in SUCC.items()}
        rbas = np_rank_mod(np.vstack([B] + [v[k][None] for k in NAMES]), p) - rB
        bs, bg = brackets(N, True), brackets(N, False)
        t = {'o': coords(theta_cochain(N)), 'Q55s': coords(bs['Q55']), 'Q2323s': coords(bs['Q2323']),
             'Q55g': coords(bg['Q55']), 'Q2323g': coords(bg['Q2323'])}
        t['Q523s'] = (coords(bs['Qmix']) - t['Q55s'] - t['Q2323s']) % p
        t['Q523g'] = (coords(bg['Qmix']) - t['Q55g'] - t['Q2323g']) % p
        A = np.vstack([v[k][None] for k in NAMES] + [B]).T
        out = {}
        for k, vec in t.items():
            ok, x, _ = np_solve_mod(A, vec, p)
            out[k] = [int(a) for a in x[:4]] if ok else None
        res[p] = (rB, rbas, out)
    (rB, rbas, o0), (_, _, o1) = res[PRIMES[0]], res[PRIMES[1]]
    log('N = %d: rank B = %d; R44, V, U, K independent mod B: %s' % (N, rB, rbas == 4))
    for k in o0:
        if o0[k] is None or o1[k] is None:
            log('   [%s] not in span' % k); continue
        c = rr(o0[k], o1[k])
        log('   [%-6s] = %s' % (k, ' + '.join('(%s) %s' % (a, b) for a, b in zip(c, NAMES))))
    c_o = rr(o0['o'], o1['o'])
    c_q = rr(o0['Q55s'], o1['Q55s'])
    x55 = c_o[0] / c_q[0]
    resid = [a - x55 * b for a, b in zip(c_o, c_q)]
    log('   SU(N), T5: x55 = [o\']_R44/[Q55s]_R44 = %s; residual [o\'] - x55 [Q55s] = %s'
        % (x55, ' + '.join('(%s) %s' % (a, b) for a, b in zip(resid, NAMES))))
log.close()
