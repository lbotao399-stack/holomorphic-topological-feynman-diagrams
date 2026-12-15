"""Q2/Q3 at fixed small N (explicit sl_N points, cs-class small_N method; two primes, CRT).
Physical D8 counterterm j = a5 j_{T5}, T5 = Sym tr X^5 (polarization, T5(X,..,X) = tr X^5).
  SU(N) stack: [o'] in span([Q55s]) ?      Q55s = 1/2{j5,j5} with the sl_N propagator
  U(N)  stack, sl_N-external sector: [o'] in span([Q55g]) ?   Q55g with the gl_N propagator (u(1) exchange)
  Q3: spans with t44 = alt([0123][4567] tr(0123)tr(4567)) (C_1-type (4,4) exchange), and with Q523, Q2323.
Also: polynomial identity T5 = (5/6) T23 on sl_3, sl_4 (e_5 = 0), checked at random points."""
import os
import sys
import numpy as np
from fractions import Fraction as Fr
from d8_lib import Log, H, np_rank_mod, np_solve_mod, ratrec, tc, cl, Samples, evaluate, evaluate_d, theta_cochain, \
    c7_generators, trace_cochain, REPS, brackets

log = Log(__file__)
PR = [1048573, 1048571]          # < 2^20 (batched int64 products exact); CRT + rational reconstruction
from d8_lib import crt_pair


def run(N, S7, S8, p, seed=0):
    rng = np.random.default_rng(seed)
    s7 = Samples(7, N, S7, rng, p)
    s8 = Samples(8, N, S8, rng, p)
    s8b = Samples(8, N, 30, rng, p)
    s5 = Samples(5, N, 40, rng, p)
    T5, T23 = tc.sym_trace_dict((5,)), tc.sym_trace_dict((2, 3))
    ev = lambda T: sum(int(c.numerator) * pow(c.denominator, p - 2, p) * s5.T(r) for r, c in T.items()) % p
    out = {'T5=5/6T23': not np.any((ev(T5) - 5 * pow(6, p - 2, p) * ev(T23)) % p),
           'T5=0': not np.any(ev(T5) % p)}
    rows, basis, r = [], [], 0
    for g in c7_generators():
        v = evaluate(g, s7)
        if not np.any(v):
            continue
        rk = np_rank_mod(np.array(rows + [v]), p)
        if rk > r:
            rows, r = rows + [v], rk
            basis.append(g)
    der, derb = s8.derived(), s8b.derived()
    Bm = np.array([evaluate_d(b, s8, der) for b in basis]).reshape(-1, S8)
    Bb = np.array([evaluate_d(b, s8b, derb) for b in basis]).reshape(-1, 30)
    rB = np_rank_mod(Bm, p) if len(Bm) else 0
    co = {'o': theta_cochain(N)}
    for k, s in SUCC.items():
        co[k] = trace_cochain(s)
    bs, bg = brackets(N, True), brackets(N, False)
    for k in ('Q55', 'Q2323', 'Qmix'):
        co[k + 's'], co[k + 'g'] = bs[k], bg[k]
    V = {k: evaluate(om, s8) for k, om in co.items()}
    Vb = {k: evaluate(om, s8b) for k, om in co.items()}
    for s in 'sg':
        for X in (V, Vb):
            X['Q523' + s] = (X['Qmix' + s] - X['Q55' + s] - X['Q2323' + s]) % p
    out['C7'], out['rB'] = r, rB
    out['rank'] = {k: np_rank_mod(np.vstack([Bm, V[k][None]]), p) - rB for k in TARGETS}

    def solve(cols, target='o'):
        A = np.vstack([V[k][None] for k in cols] + [Bm]).T
        ok, x, _ = np_solve_mod(A, V[target], p)
        rk = np_rank_mod(np.vstack([V[k][None] for k in cols] + [Bm]), p) - rB
        if not ok:
            return (False, rk, None, None)
        Ab = np.vstack([Vb[k][None] for k in cols] + [Bb]).T
        res = not np.any((Ab @ x - Vb[target]) % p)
        return (True, rk, [int(a) for a in x[:len(cols)]] if rk == len(cols) else None, res)
    out['tests'] = {name: solve(cols, tg) for name, cols, tg in TESTS(N)}
    return out


SUCC = {'R44': (1, 2, 3, 0, 5, 6, 7, 4), 'V': (1, 0, 3, 2, 5, 6, 7, 4), 'U': (1, 0, 3, 4, 2, 6, 7, 5),
        'K': (1, 0, 3, 2, 5, 4, 7, 6)}
TARGETS = ['o', 'Q55s', 'Q55g', 'Q2323s', 'Q2323g', 'Q523s', 'Q523g', 'R44', 'V', 'U', 'K']


def TESTS(N):
    t = [('SU(N): o = x Q55s', ['Q55s'], 'o'),
         ('U(N) sl-sector: o = x Q55g', ['Q55g'], 'o'),
         ('SU(N): o = x Q2323s', ['Q2323s'], 'o'),
         ('o = x R44 + y V + z U (<= 3 traces)', ['R44', 'V', 'U'], 'o'),
         ('SU(N) + 3-trace: o = x Q55s + y V + z U', ['Q55s', 'V', 'U'], 'o'),
         ('U(N) + (4|4): o = x Q55g + y R44', ['Q55g', 'R44'], 'o')]
    for k in ['Q55s', 'Q2323s', 'R44', 'V', 'U', 'K', 'Q55g', 'Q2323g']:
        t.append(('%s = y o' % k, ['o'], k))
    if N >= 5:
        t += [('SU(N): o = Q55s, Q523s, Q2323s', ['Q55s', 'Q523s', 'Q2323s'], 'o'),
              ('U(N): o = Q55g, Q523g, Q2323g', ['Q55g', 'Q523g', 'Q2323g'], 'o')]
    return t


CFG = {2: (40, 100), 3: (40, 100), 4: (80, 220), 5: (80, 220)}
Ns = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5]
log('primes', PR)
for N in Ns:
    S7, S8 = CFG.get(N, (100, 300))
    R = [run(N, S7, S8, p) for p in PR]
    a, b = R
    log('sl_%d: T5 = (5/6) T23 on sl_N: %s; T5 = 0 on sl_N: %s; dim C^7_inv >= %d, rank B = %d (S8 = %d); primes agree on ranks: %s'
        % (N, a['T5=5/6T23'], a['T5=0'], a['C7'], a['rB'], S8, a['rank'] == b['rank'] and a['rB'] == b['rB']))
    log('   rank[B;t] - rank B:', a['rank'])
    for name, cols, tg in TESTS(N):
        ok, rk, x, res = a['tests'][name]
        ok1, rk1, x1, res1 = b['tests'][name]
        if not ok:
            log('   %-44s NOT solvable (rank of cols mod B = %d); other prime: %s' % (name, rk, 'same' if not ok1 else 'DIFFERS'))
            continue
        if x is None or x1 is None:
            log('   %-44s solvable, cols dependent mod B (rank %d); fresh residual zero: %s' % (name, rk, res))
            continue
        xs = [ratrec(*crt_pair(u, PR[0], v, PR[1])) for u, v in zip(x, x1)]
        log('   %-44s x = %s  (fresh residual zero: %s, %s)' % (name, xs, res, res1))
        if name.startswith('SU(N): o = Q55s, Q523s'):
            log('      Veronese x523^2 - x55 x2323 =', xs[1] ** 2 - xs[0] * xs[2])
log.close()
