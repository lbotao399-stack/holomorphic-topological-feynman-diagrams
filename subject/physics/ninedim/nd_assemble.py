"""nd_assemble: a^2 from the BV Feynman rules on a Cartan test field, sl_3, kappa = tr; (H,1) = (2,1) [5d check] and (4,1).

Test field (k = 1..2H-1 ghosts, one top form):
  A_test = sum_{m<2H} xi_m X_m e^{p_m.z} + X_{2H} e^{p_{2H}.z} chi(x) theta^0...theta^H,  X_m in the Cartan, sum p = 0,
  xi_m odd parameters.  {S, I_2}[A_test] = 0 (D A_test = 0, [A_test, A_test] = 0), so the hbar^2 QME on A_test reads
  O_2[A_test] + a^2 (1/2){F_w, F_w}[A_test] = 0,   a^2 = -D_O / D_Q,
  D_O, D_Q := coefficients of xi_1...xi_{2H-1} int chi d^{2H+1}x.
Theta graphs (I_0 = (1/6) int Omega kappa(A,[A,A]), f_abc = kappa(T_a,[T_b,T_c])):
  D_O = sum_G |Aut G|^{-1} v_H^{-1} (-sigma_W(G)) R~ (4pi)^{-(2H+1)} sum_beta sgn(beta) C_G(X_beta) K_G(p_beta; 0),
  (-1): xi-block past the odd heat kernel; sigma_W: super-Wick permutation sign; R~ from nd_face.log; K_G closed form (nd_kernels.log).
Tree (J_1 = a F_w, F_w = (1/r!) int Omega w(A,...,A)):
  D_Q = (1/2) sum_{s,s'} sum_beta v_H (-1) sigma_W(s,s') sgn(beta) Bdet(r_beta) V_0 V_1 (colour T kappa^{-1} T),
  contracted-leg momentum q_v = -(sum of external momenta at v).
Exact: colour sums mod 4 primes + CRT + rational reconstruction; small prefactors in Fractions.
Cross-check with the cs-class cochains (Detector.o_prime, half_bracket_tensor) on the same (h, p) for H = 4: eps, U' separately."""
import itertools
import math
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, permutations
import numpy as np
import sympy as sp
from nd_lib import theta_graph, det, parity

LOG = open(__file__.replace('.py', '.log') if len(sys.argv) < 2 else __file__.replace('.py', '_%s.log' % '_'.join(sys.argv[1:])), 'w')
T0 = time.time()


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')
    LOG.flush()


PRIMES = []
q = 2 ** 28
while len(PRIMES) < 4:
    q = sp.prevprime(q)
    PRIMES.append(int(q))


def crt(res):
    x, m = 0, 1
    for r, p in zip(res, PRIMES):
        # x = r mod p
        t = ((r - x) * pow(m, -1, p)) % p
        x, m = x + m * t, m * p
    return x, m


def ratrec(x, m):
    """rational reconstruction of x mod m."""
    a0, a1 = m, x % m
    b0, b1 = 0, 1
    bound = math.isqrt(m // 2)
    while a1 > bound:
        qq = a0 // a1
        a0, a1 = a1, a0 - qq * a1
        b0, b1 = b1, b0 - qq * b1
    if b1 == 0 or abs(b1) > bound:
        raise ValueError('no reconstruction')
    return Fr(a1, b1) if b1 > 0 else Fr(-a1, -b1)


def fmod(c, p):
    c = Fr(c)
    return (c.numerator % p) * pow(c.denominator % p, -1, p) % p


# ----------------------------------------------------------------------------- sl_3, kappa = tr
N = 3


def E(i, j):
    M = [[0] * N for _ in range(N)]
    M[i][j] = 1
    return M


BASIS = [[[1, 0, 0], [0, -1, 0], [0, 0, 0]], [[0, 0, 0], [0, 1, 0], [0, 0, -1]]] + \
        [E(i, j) for i in range(N) for j in range(N) if i != j]
DIM = len(BASIS)


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(N)) for j in range(N)] for i in range(N)]


def tr(A):
    return sum(A[i][i] for i in range(N))


def madd(*Ms):
    return [[sum(M[i][j] for M in Ms) for j in range(N)] for i in range(N)]


def mscale(c, A):
    return [[c * x for x in r] for r in A]


KAP = [[Fr(tr(mm(a, b))) for b in BASIS] for a in BASIS]
KINV = sp.Matrix(KAP).inv()
KINV = [[Fr(int(sp.Rational(KINV[i, j]).p), int(sp.Rational(KINV[i, j]).q)) for j in range(DIM)] for i in range(DIM)]
F = [[[tr(mm(BASIS[a], madd(mm(BASIS[b], BASIS[c]), mscale(-1, mm(BASIS[c], BASIS[b]))))) for c in range(DIM)]
      for b in range(DIM)] for a in range(DIM)]
DSYM = [[[tr(mm(BASIS[a], madd(mm(BASIS[b], BASIS[c]), mm(BASIS[c], BASIS[b])))) for c in range(DIM)]
         for b in range(DIM)] for a in range(DIM)]


def cartan(c):
    return madd(mscale(c[0], BASIS[0]), mscale(c[1], BASIS[1]))


def coords(X):
    """coordinates of a traceless matrix in BASIS (Cartan part by diagonal)."""
    v = [Fr(0)] * DIM
    v[0] = Fr(X[0][0])
    v[1] = Fr(X[0][0] + X[1][1])
    k = 2
    for i in range(N):
        for j in range(N):
            if i != j:
                v[k] = Fr(X[i][j])
                k += 1
    return v


def P23(X):
    return tr(mm(X, X)) * tr(mm(mm(X, X), X))


def polarize5(Ys):
    """T(Y_1..Y_5) = (1/5!) sum_{S} (-1)^{5-|S|} P23(sum_S Y), T(X,...,X) = tr X^2 tr X^3."""
    tot = Fr(0)
    for k in range(1, 6):
        for S in combinations(range(5), k):
            tot += (-1) ** (5 - k) * P23(madd(*[Ys[s] for s in S]))
    return tot / 120


# ----------------------------------------------------------------------------- theta graphs
R_TILDE = {2: Fr(-256), 4: Fr(65536)}          # nd_face.log
SHAPES = {2: [(1, 3, 3), (2, 2, 3)], 4: [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)]}
AUT = {(1, 3, 3): 4, (2, 2, 3): 4, (1, 5, 5): 4, (2, 4, 5): 2, (3, 3, 5): 4, (3, 4, 4): 4}
# K/pi in htk labels (nd_kernels.log): list of (coef, I, J) with K/pi = sum coef [lam_I][lam_J]
KFORM = {(1, 3, 3): [(Fr(-1, 20), (1, 2), (3, 4))], (2, 2, 3): [(Fr(1, 30), (1, 2), (3, 4))],
         (1, 5, 5): [(Fr(1, 5184), (1, 2, 3, 4), (5, 6, 7, 8))], (2, 4, 5): [(Fr(-1, 9072), (1, 2, 3, 4), (5, 6, 7, 8))],
         (3, 3, 5): [(Fr(1, 10080), (1, 2, 3, 4), (5, 6, 7, 8))],
         (3, 4, 4): [(Fr(-1, 22680), (1, 2, 3, 4), (5, 6, 7, 8)), (Fr(1, 22680), (1, 2, 3, 5), (4, 6, 7, 8)),
                     (Fr(-1, 22680), (1, 2, 4, 5), (3, 6, 7, 8))]}


def theta_tokens(l):
    """superfields in original order: vertex-major; local order: bivalent [ext, in-end, out-end], trivalent half-edges
    in edge order.  Returns tokens, local index lists."""
    V, edges, interior = theta_graph(l)
    toks = []
    for v in range(V):
        inc = [(e, end) for e in range(len(edges)) for end in (0, 1) if edges[e][end] == v]
        if 0 < v < V - 1:
            toks.append(('ext', v))
        toks.extend(('he', e, end) for e, end in inc)
    return V, edges, interior, toks


def wick_sign_theta(l):
    V, edges, interior, toks = theta_tokens(l)
    pos = {t: i for i, t in enumerate(toks)}
    target = []
    for e in range(len(edges)):
        a, b = pos[('he', e, 0)], pos[('he', e, 1)]
        assert a < b
        target += [a, b]
    target += [pos[('ext', v)] for v in range(1, V - 1)]
    return -1 if parity(target) else 1


def theta_colour_sums(l, Xc, moms, H, p):
    """S_G = sum_beta sgn(beta) C_G(X_beta) Kform_G(p_beta)/[prefactor], mod p, returned per KFORM term combined.
    Xc[m]: Cartan coefficient pairs, moms[m]: momenta (m = 0..2H-1); vertex v = 1..2H gets component beta(v)."""
    V, edges, interior = theta_graph(l)
    Fp = np.array([[[F[a][b][c] % p for c in range(DIM)] for b in range(DIM)] for a in range(DIM)], dtype=np.int64)
    Kp = np.array([[fmod(KINV[a][b], p) for b in range(DIM)] for a in range(DIM)], dtype=np.int64)
    M = [(Xc[m][0] * Fp[0] + Xc[m][1] * Fp[1]) % p for m in range(2 * H)]     # (M_m)_{bc} = f_{x b c} h_m^x

    def mmp(A, B):
        return (A @ B) % p
    pathcache = {}

    def path(tup):
        if tup not in pathcache:
            P = Kp.copy()
            for m in tup:
                P = mmp(mmp(P, M[m]), Kp)
            pathcache[tup] = P
        return pathcache[tup]
    nvert = 2 * H
    perms = list(permutations(range(nvert)))
    sg = np.array([-1 if parity(b) else 1 for b in perms], dtype=np.int64)
    # Kform values
    terms = KFORM[l]
    pre = terms[0][0]
    rel = [(c / pre, I, J) for c, I, J in terms]
    def br(vs):
        return int(det([[vs[c][r] for c in range(H)] for r in range(H)]))
    minor = {}
    for k in (H,):
        for S in permutations(range(nvert), k):
            minor[S] = br([moms[m] for m in S]) % p
    total = 0
    CH = 2520
    lens = [len(x) for x in interior]
    for c0 in range(0, len(perms), CH):
        chunk = perms[c0:c0 + CH]
        PA = np.stack([path(tuple(b[0:lens[0]])) for b in chunk])
        PB = np.stack([path(tuple(b[lens[0]:lens[0] + lens[1]])) for b in chunk])
        PC = np.stack([path(tuple(b[lens[0] + lens[1]:])) for b in chunk])
        T1 = np.einsum('abc,nad->ndbc', Fp, PA) % p
        T2 = np.einsum('ndbc,nbe->ndec', T1, PB) % p
        T3 = np.einsum('ndec,ncf->ndef', T2, PC) % p
        Cc = np.einsum('ndef,def->nde', T3, Fp) % p
        Cc = Cc.sum(axis=2) % p
        Cc = Cc.sum(axis=1) % p
        Dv = np.zeros(len(chunk), dtype=np.int64)
        for cr, I, J in rel:
            crp = fmod(cr, p)
            for n, b in enumerate(chunk):
                # vertex v (1..2H) carries component b[v-1]
                Dv[n] = (Dv[n] + crp * minor[tuple(b[v - 1] for v in I)] % p * minor[tuple(b[v - 1] for v in J)]) % p
        total = (total + int((sg[c0:c0 + CH] * Cc % p * Dv % p).sum())) % p
    return total, pre


# ----------------------------------------------------------------------------- tree
def tree_sum(H, Xc, moms, top):
    """D_Q / v_H (exact Fractions) for F_w with w = j_23 (H = 4) or D (H = 2)."""
    r = 5 if H == 4 else 3
    nvert = 2 * H
    Xs = [cartan(c) for c in Xc]
    # colour vectors u_S[a] = V(X_S, T_a) (symmetric vertex tensor), S a set of r-1 components
    u = {}
    for S in combinations(range(nvert), r - 1):
        if H == 4:
            u[S] = [polarize5([Xs[m] for m in S] + [BASIS[a]]) for a in range(DIM)]
        else:
            x0, x1 = (coords(Xs[m]) for m in S)
            u[S] = [sum(DSYM[a][b][c] * x0[b] * x1[c] for b in range(DIM) for c in range(DIM)) for a in range(DIM)]
    col = {}
    for S in combinations(range(nvert), r - 1):
        Sc = tuple(m for m in range(nvert) if m not in S)
        col[S] = sum(u[S][a] * KINV[a][b] * u[Sc][b] for a in range(DIM) for b in range(DIM) if KINV[a][b] != 0)

    def br(vs):
        return det([[vs[c][i] for c in range(H)] for i in range(H)])
    # Berezin det B_0 B_1 [prod_a (th_0^a - th_1^a) th_r^top], columns (0,a),(1,a)
    D = H + 1
    bdet = {}
    for rv in (0, 1):
        rows = []
        for a in range(D):
            row = [0] * (2 * D)
            row[a] += 1
            row[D + a] -= 1
            rows.append(row)
        for a in range(D):
            row = [0] * (2 * D)
            row[rv * D + a] = 1
            rows.append(row)
        bdet[rv] = int(det(rows))
    def idet(vs):
        if len(vs) == 2:
            return vs[0][0] * vs[1][1] - vs[0][1] * vs[1][0]
        return int(det([[vs[c][i] for c in range(H)] for i in range(H)]))
    sw = [[(-1 if parity([s, r + s2] + [i for i in range(2 * r) if i not in (s, r + s2)]) else 1)
           for s2 in range(r)] for s in range(r)]
    dleg = list(range(1, 5)) if H == 4 else [0, 1]          # differentiated legs
    vden = 1 if H == 4 else 6
    tot = Fr(0)
    acc = {}
    for b in permutations(range(nvert)):
        comp0, comp1 = b[:r - 1], b[r - 1:]
        rv = 0 if top in comp0 else 1
        vv = []
        for comp in (comp0, comp1):
            q = [-sum(moms[c][i] for c in comp) for i in range(H)]
            row = []
            for s in range(r):
                m = [None] * r
                m[s] = q
                for leg, c in zip([i for i in range(r) if i != s], comp):
                    m[leg] = moms[c]
                row.append(idet([m[i] for i in dleg]))
            vv.append(row)
        W = sum(sw[s][s2] * vv[0][s] * vv[1][s2] for s in range(r) for s2 in range(r))
        if W == 0:
            continue
        key = tuple(sorted(comp0))
        sgnb = -1 if parity(b) else 1
        acc[key] = acc.get(key, 0) + sgnb * bdet[rv] * W
    for key, v in acc.items():
        tot += v * col[key]
    tot /= vden * vden
    return Fr(1, 2) * (-1) * tot


# ----------------------------------------------------------------------------- run
Hs = [int(x) for x in sys.argv[1:]] or [2, 4]
SEEDS = 2
rng = random.Random(9)
for H in Hs:
    vH = 2 ** H
    nvert = 2 * H
    log('## (H,T) = (%d,1), sl_3, kappa = tr; %d ghosts + 1 top form; v_H = %d, R~ = %s' % (H, nvert - 1, vH, R_TILDE[H]))
    for l in SHAPES[H]:
        log('   theta%s: sigma_W = %+d, |Aut| = %d, K/pi = %s' % (l, wick_sign_theta(l), AUT[l], KFORM[l]))
    for seed in range(SEEDS):
        while True:
            Xc = [[rng.randint(-2, 2), rng.randint(-2, 2)] for _ in range(nvert)]
            moms = [[rng.randint(-2, 2) for _ in range(H)] for _ in range(nvert - 1)]
            moms.append([-sum(m[i] for m in moms) for i in range(H)])
            dhp = det([[Xc[v][i] * moms[v][k] for i in range(2) for k in range(H)] for v in range(nvert)])
            if dhp != 0:
                break
        top = nvert - 1
        # theta sums
        DO = Fr(0)
        for l in SHAPES[H]:
            res = []
            for p in PRIMES:
                s_, pre = theta_colour_sums(l, Xc, moms, H, p)
                res.append(s_)
            S_G = ratrec(*crt(res))
            contrib = Fr(1, AUT[l]) / vH * (-wick_sign_theta(l)) * R_TILDE[H] * pre * S_G
            log('   seed %d theta%s: sum_beta sgn C K/(pi pre) = %s, contribution x (4pi)^{%d}/pi = %s'
                % (seed, l, S_G, 2 * H + 1, contrib))
            DO += contrib
        # D_O = DO * pi / (4 pi)^{2H+1}
        DQ = vH * tree_sum(H, Xc, moms, top)
        a2 = -DO / DQ / Fr(4 ** (2 * H + 1))         # times pi^{1 - (2H+1)} = pi^{-2H}
        log('   seed %d: det(h x p) = %s;  D_O = %s pi^{-%d};  D_Q = %s;  a^2 = -D_O/D_Q = %s pi^{-%d}'
            % (seed, dhp, DO / Fr(4 ** (2 * H + 1)), 2 * H, DQ, a2, 2 * H))
        log('            D_O/det = %s pi^{-%d}, D_Q/det = %s' % (DO / Fr(4 ** (2 * H + 1)) / dhp, 2 * H, DQ / dhp))
        if H == 4:
            # cs-class cochains on the same (h, p): o'(x), 1/2{j,j}(x)
            import os
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'replay_cs'))
            import common  # noqa: F401  (sets sys.path for lie)
            import lie
            import cartan_lib as cl
            L = lie.build('A2')
            Wt = [[1, 0], [-1, 1], [0, -1]]
            P23c = lambda x: sum(sum(w[i] * x[i] for i in range(2)) ** 2 for w in Wt) * sum(sum(w[i] * x[i] for i in range(2)) ** 3 for w in Wt)
            ores, qres = [], []
            for p in PRIMES:
                det_ = cl.Detector(L, p)
                hc = np.array(Xc, dtype=np.int64)
                mom = np.array(moms, dtype=np.int64)
                ores.append(det_.o_prime(hc, mom))
                T = cl.sym_tensor_from_poly(P23c, 2, p)
                qres.append(cl.half_bracket_tensor(L, T, hc, mom, p))

            def two(rs):
                return ratrec(*crt(rs))
            op, qj = two(ores), two(qres)
            # F_w[A_test] = v_H w(x) xi.. int chi  =>  U' = D_O 1024 pi^8/(v_H o'),  eps = D_Q/(v_H qj)
            Up = DO / Fr(4 ** 9) * 1024 / (vH * op)
            eps = DQ / (vH * qj)
            log('            cs-class: o\'(x) = %s (/det = %s), 1/2{j,j}(x) = %s (/det = %s)' % (op, op / dhp, qj, qj / dhp))
            log('            U\' = D_O 1024 pi^8/(v_H o\') = %s;  eps = D_Q/(v_H 1/2{j,j}) = %s;  eps U\' = %s' % (Up, eps, eps * Up))
log('# done in %.1f s' % (time.time() - T0))
