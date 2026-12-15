"""nd_face: physical UV-face integrand of each theta graph versus the htk face density.

For (H,1), H in {2, 4}, theta graphs in htk labelling, heat edge e*, top-form test leg at bivalent vertex r:
  Phi'_{e*}(t) = (4pi)^{-(2H+1)} U^{-(2H+1)/2} prod_{f != e*} t_f^{-1} S_{e*,r}(t),
  S = sum over omission sequences of Berezin coefficient (B_0..B_{V-1} of K prod P theta_r^top) x Gaussian moments.
  htk: t_{e*} D(t) = (-1)^{e*} U^{-(2H+1)/2} [A_12 ^ prod psi]_{dt_{I minus e*}}.
Claim checked: R~ := (4pi)^{2H+1} Phi'_{e*} / (t_{e*} D) is independent of e*, t, lambda (exact).
Checks: htk density = code/htk brute.density; Berezin factorization = direct (DV)x(DV) determinant (nonzero cases counted).
"""
import random
import sys
import time
from nd_lib import *
import htk
from htk import brute

LOG = open(__file__.replace('.py', '.log') if len(sys.argv) < 2 else __file__.replace('.py', '_%s.log' % sys.argv[1]), 'w')
T0 = time.time()


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')
    LOG.flush()


rng = random.Random(20261215)
CASES = {2: [(1, 3, 3), (2, 2, 3)], 4: [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)]}
Hs = [int(x) for x in sys.argv[1:]] or [2, 4]
NSAMP = 3
for H in Hs:
    D = H + 1
    log('## H = %d, D = %d' % (H, D))
    for l in CASES[H]:
        V, edges, interior = theta_graph(l)
        G, _ = htk.theta(*l)
        assert list(G.edges) == edges
        C = cycle_matrix(V, edges, interior)
        # density cross-check vs htk brute
        t = [Fr(rng.randint(1, 9)) for _ in edges]
        lam = [[rng.randint(-4, 4) for _ in range(H)] for _ in range(V - 1)]
        net = Network(V, edges, t, lam, H)
        dens = brute.density(G, t, lam, T=1)
        okd = all(htk_top_coef(net, C, es) * (-1) ** es / t[es] / net.U ** H == dens.coeff for es in range(len(edges)))
        # Berezin factorization vs direct determinant, nonzero cases
        seqs = seq_table(len(edges) - 1, D)
        nz = bad = 0
        for trial in range(60):
            es = rng.randrange(len(edges))
            r = rng.choice([v for v in range(1, V - 1)])
            P = [e for e in range(len(edges)) if e != es]
            pd = pair_dets(V, edges, es, r)
            a, p, pairs = seqs[rng.randrange(len(seqs))]
            fact = s_col(V, D) * (-1) ** p
            for d in range(D):
                fact *= pd[(P[pairs[d][0]], P[pairs[d][1]])]
            full = berezin_full(V, D, edges, es, r, a)
            bad += fact != full
            nz += full != 0
        log('theta%s: htk density = brute.density on all %d faces: %s;  Berezin factorization: %d/60 agree (%d nonzero)'
            % (l, len(edges), okd, 60 - bad, nz))
        for r in range(1, V - 1):
            vals = set()
            for s in range(NSAMP):
                t = [Fr(rng.randint(1, 12)) for _ in edges]
                lam = [[rng.randint(-5, 5) for _ in range(H)] for _ in range(V - 1)]
                net = Network(V, edges, t, lam, H)
                for es in range(len(edges)):
                    R, S, coef = face_ratio(net, edges, C, es, r)
                    vals.add(R if R is not None else ('density 0, S = %s' % S))
            log('   r = %d: R~ over %d faces x %d samples: %s' % (r, len(edges), NSAMP, sorted(vals, key=str)))
log('# done in %.1f s' % (time.time() - T0))
