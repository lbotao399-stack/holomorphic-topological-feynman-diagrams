"""Check (b') at T=1, kappa = 0: Theorem thm:thetaT1 step by step and against evaluate(), H = 0..4; exact rationals.

U1 Euler form    Pf A = A_12 = eps * iota_E(dT1 dT2 dT3) / (2U), C = (eps c1, c2), eps = (-1)^{l2-1}, det(B^T;C) > 0
                 (2-form evaluated on random vector pairs at random t)
U2 chart density U^{-H} (Pf A ^ prod_{i,r} psi^i_r)(d_g1, d_g2, d_s) = eps (-1)^{(l2-1)H + C(H,2)} R F(g) / (2 g1 g2 g3),
                 F = c g1^lb1 g2^lb2 g3^lb3, i.e. Omega = (eps/2)(g1 g2 g3)^{-1/2} (...) after U^{1/2} = R (g1g2g3)^{-1/2};
                 orientation sgn det[t; d_g1 t; d_g2 t; d_s t] = (-1)^{l2-1}  (random chart points, general sources)
U3 Jacobian      det[(g^ - pi e_k) (x) lam_{k,j}] = c g1^lb1 g2^lb2 g3^lb3 pi^H, g1, g2, g3 independent, pi = sum g,
                 c = (-1)^{l1 + l2 + (l2-1) lb1} Sp(lam1; lam2 | lam3),  lb_k = H + 1 - l_k
U4 Dirichlet     int_{simplex} g1^{lb1-1/2} g2^{lb2-1/2} g3^{lb3-1/2} = prod Gamma(lb_k + 1/2) / Gamma(H + 3/2)  (mpmath, 30 digits)
U5 values        closed form = evaluate(edges, H, 1, lam), value {'pi^1': ...}, general and anomaly sources
U6 controls      (a) calc:controls (s04): position-space values of theta(1,D,D), (0,1)..(5,1), htk labelling;
                 (b) Paper II (2,1) 5d CS: K_133 = -(pi/20)[l21 l22][l31 l32], K_223 = (pi/30)[l11 l21][l31 l32],
                     K/|Aut| in ratio -3 : 2 (eq:o2);  (c) ht-d2 (1,1): K_{Theta_122} = (pi/3) l^2 at l21 = -l31 = l
"""
import sys
import os
import time
import json
import random
from fractions import Fraction as F
from math import comb
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'code'))
sys.path.insert(0, os.path.join(REPO, 'subject', 'evaluator'))
sys.path.insert(0, HERE)
from theta_lib import (theta_graph, lam_list, det, bracket, split_pairing, closed_form_t1,  # noqa: E402
                       gamma_half, aut_order)
from check_kernels import network_currents  # noqa: E402
from check_enum_T1 import thetas_t1  # noqa: E402
from evaluate import evaluate  # noqa: E402

rng = random.Random(20261214)
counts = {}


def tally(key, ok):
    a, b = counts.get(key, (0, 0))
    counts[key] = (a + bool(ok), b + 1)
    return ok


def rq(lo=-7, hi=7, den=4):
    return F(rng.randint(lo, hi), rng.randint(1, den))


def rand_sources(l, H, anomaly=False):
    edges, lab = theta_graph(l)
    inner = [key for key in lab if key not in ('w', 'u')]
    lam = {key: [rq() for _ in range(H)] for key in inner}
    if anomaly:
        lam['w'] = [F(0)] * H
        if inner:
            lam[inner[-1]] = [-sum(lam[k][i] for k in inner[:-1]) for i in range(H)]
    else:
        lam['w'] = [rq() for _ in range(H)]
    return lam


def cycle_matrix(l):
    """C = (eps c1, c2), c_q = P_q - P_3 (edge indicator, standard edge order), eps = (-1)^{l2-1}."""
    eps = -1 if (l[1] - 1) % 2 else 1
    C = []
    for r, sg in ((1, eps), (2, 1)):
        row = []
        for k, lk in enumerate(l, start=1):
            row += [sg * (1 if k == r else (-1 if k == 3 else 0))] * lk
        C.append(row)
    return C, eps


def path_index(l):
    out, off = [], 0
    for lk in l:
        out.append(list(range(off, off + lk)))
        off += lk
    return out


def form_det(forms, vecs):
    return det([[sum(F(a) * b for a, b in zip(fm, v)) for v in vecs] for fm in forms])


def euler_pieces(C, t):
    """M, U, M^{-1}, one-forms dM_{rs} (coefficient vectors)."""
    N = len(t)
    M = [[sum(C[r][e] * t[e] * C[s][e] for e in range(N)) for s in range(2)] for r in range(2)]
    U = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    Minv = [[M[1][1] / U, -M[0][1] / U], [-M[1][0] / U, M[0][0] / U]]
    dM = [[[C[r][e] * C[s][e] for e in range(N)] for s in range(2)] for r in range(2)]
    return M, U, Minv, dM


def check_U1(H, l):
    edges, lab = theta_graph(l)
    N, nv = len(edges), len(lab)
    C, eps = cycle_matrix(l)
    BT = [[(1 if v == e[0] else 0) - (1 if v == e[1] else 0) for e in edges] for v in range(nv - 1)]
    ok = det(BT + C) > 0
    t = [F(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(N)]
    M, U, Minv, dM = euler_pieces(C, t)
    P = path_index(l)
    dT = [[1 if e in P[k] else 0 for e in range(N)] for k in range(3)]
    for _ in range(3):
        u = [rq() for _ in range(N)]
        v = [rq() for _ in range(N)]
        A12 = F(0)
        for a in range(2):
            for b in range(2):
                al, be = dM[0][a], dM[b][1]
                A12 += -F(1, 2) * Minv[a][b] * (sum(x * y for x, y in zip(al, u)) * sum(x * y for x, y in zip(be, v)) -
                                                 sum(x * y for x, y in zip(al, v)) * sum(x * y for x, y in zip(be, u)))
        iota = form_det(dT, [t, u, v])
        ok &= (A12 == eps * iota / (2 * U))
    return tally('U1 Euler form Pf A = eps iota_E(dT^3)/(2U), det(B^T;C) > 0', ok)


def chart(l, R, g, s):
    """t(R, g1, g2, s) and the coordinate vectors d/dg1, d/dg2, d/ds_{k,j} (label order)."""
    g3 = 1 - g[0] - g[1]
    gam = [g[0], g[1], g3]
    T = [R / gk for gk in gam]
    t, dg1, dg2, ds = [], [], [], []
    dT1 = [-R / gam[0] ** 2, 0, R / g3 ** 2]
    dT2 = [0, -R / gam[1] ** 2, R / g3 ** 2]
    svec = {}
    for k in range(3):
        sk = [F(1)] + s[k] + [F(0)]
        for j in range(l[k]):
            t.append(T[k] * (sk[j] - sk[j + 1]))
            dg1.append(dT1[k] * (sk[j] - sk[j + 1]))
            dg2.append(dT2[k] * (sk[j] - sk[j + 1]))
        svec[k] = sk
    off = [0, l[0], l[0] + l[1]]
    for k in range(3):
        for j in range(1, l[k]):
            v = [F(0)] * len(t)
            v[off[k] + j] += T[k]       # t_{k,j} = T_k (s_j - s_{j+1})
            v[off[k] + j - 1] -= T[k]   # t_{k,j-1} = T_k (s_{j-1} - s_j)
            ds.append(v)
    return t, dg1, dg2, ds


def F_poly(l, lam, H, gam):
    """det[(g^ - pi e_k) (x) lam_{k,j}], gam = (g1, g2, g3) independent, pi = sum."""
    pi = sum(gam)
    cols = []
    for k in (1, 2, 3):
        a = (gam[0] - pi * (k == 1), gam[1] - pi * (k == 2))
        for j in range(1, l[k - 1]):
            v = lam[(k, j)]
            cols.append([a[0] * F(x) for x in v] + [a[1] * F(x) for x in v])
    n = len(cols)
    return det([[cols[c][r] for c in range(n)] for r in range(n)]) if n else F(1)


def c_coef(l, lam, H):
    l1, l2, l3 = l
    lb1 = H + 1 - l1
    V = [[lam[(k, j)] for j in range(1, l[k - 1])] for k in (1, 2, 3)]
    sg = -1 if (l1 + l2 + (l2 - 1) * lb1) % 2 else 1
    return sg * split_pairing(V[0], V[1], V[2], H)


def check_U2(H, l):
    edges, lab = theta_graph(l)
    N = len(edges)
    C, eps = cycle_matrix(l)
    lam = rand_sources(l, H)
    R = F(rng.randint(1, 9), rng.randint(1, 4))
    a, b, c = rng.randint(1, 6), rng.randint(1, 6), rng.randint(1, 6)
    g = [F(a, a + b + c), F(b, a + b + c)]
    gam = [g[0], g[1], 1 - g[0] - g[1]]
    s = []
    for k in range(3):
        vals = sorted(rng.sample(range(1, 60), l[k] - 1), reverse=True)
        s.append([F(x, 60) for x in vals])
    t, dg1, dg2, ds = chart(l, R, g, s)
    vecs = [dg1, dg2] + ds
    y = network_currents(l, lam, t, H)
    M, U, Minv, dM = euler_pieces(C, t)
    psi = [[C[r][e] * y[e][i] * 1 for e in range(N)] for i in range(H) for r in range(2)]   # i outer, r inner
    lhs = F(0)
    for p in range(2):
        for q in range(2):
            lhs += -F(1, 2) * Minv[p][q] * form_det([dM[0][p], dM[q][1]] + psi, vecs)
    lhs /= U ** H
    lb = [H + 1 - lk for lk in l]
    Fg = c_coef(l, lam, H) * gam[0] ** lb[0] * gam[1] ** lb[1] * gam[2] ** lb[2]
    sg = -1 if ((l[1] - 1) * H + comb(H, 2)) % 2 else 1
    rhs = eps * sg * R * Fg / (2 * gam[0] * gam[1] * gam[2])
    ok1 = tally('U2 chart density U^{-H} PfA^prod psi = eps(-1)^{(l2-1)H+C(H,2)} R F/(2 g1g2g3)', lhs == rhs)
    ok2 = tally('U2 orientation sgn det[t; d_g t; d_s t] = (-1)^{l2-1}',
                (form_det([[F(int(i == e)) for e in range(N)] for i in range(N)], [t] + vecs) > 0) == ((l[1] - 1) % 2 == 0))
    ok3 = tally('U2 U = R^2/(g1 g2 g3)', U == R ** 2 / (gam[0] * gam[1] * gam[2]))
    return ok1 and ok2 and ok3


def check_U3(H, l):
    lam = rand_sources(l, H)
    gam = [F(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(3)]
    lb = [H + 1 - lk for lk in l]
    rhs = c_coef(l, lam, H) * gam[0] ** lb[0] * gam[1] ** lb[1] * gam[2] ** lb[2] * sum(gam) ** H
    return tally('U3 Jacobian F = c g^lb pi^H', F_poly(l, lam, H, gam) == rhs)


def check_U4(H, l):
    """Dirichlet integral by quadrature: g1 = r u, g2 = r (1-u), r = sin^2 phi, u = sin^2 theta (smooth integrand)."""
    mp.mp.dps = 30
    a, b, c = [H + 1 - lk + mp.mpf(1) / 2 for lk in l]
    f = lambda ph, th: 4 * mp.sin(ph) ** (2 * a + 2 * b - 1) * mp.cos(ph) ** (2 * c - 1) * \
        mp.sin(th) ** (2 * a - 1) * mp.cos(th) ** (2 * b - 1)  # noqa: E731
    val = mp.quad(f, [0, mp.pi / 2], [0, mp.pi / 2])
    ex = mp.gamma(a) * mp.gamma(b) * mp.gamma(c) / mp.gamma(a + b + c)
    lb = [H + 1 - lk for lk in l]
    rat = gamma_half(lb[0]) * gamma_half(lb[1]) * gamma_half(lb[2]) / gamma_half(H + 1)
    ok = abs(val - ex) < mp.mpf(10) ** -20 and abs(ex - mp.mpf(rat.numerator) / rat.denominator * mp.pi) < mp.mpf(10) ** -25
    return tally('U4 Dirichlet, half-integer exponents (mpmath 20 digits; Gamma ratio in Q pi)', ok)


def check_U5(H, l, anomaly):
    lam = rand_sources(l, H, anomaly)
    edges, lab = theta_graph(l)
    r = evaluate(edges, H, 1, lam_list(l, lam, H))
    cf = closed_form_t1(l, lam, H)
    val = {k: v for k, v in r.value.items() if v != 0} if r.kind == 'exact' else None
    ok = r.kind == 'exact' and val == ({'pi^1': cf} if cf != 0 else {})
    if not ok:
        print('MISMATCH', H, l, anomaly, r.kind, r.value, cf)
    return tally('U5 closed form = evaluate(edges,H,1,lam) (%s sources)' % ('anomaly' if anomaly else 'general'), ok)


def check_U6a():
    recs = []
    for name in ('controls.jsonl', 'controls_validation.jsonl'):
        recs += open(os.path.join(REPO, 'subject', 'foundations', 'defects', name)).read().splitlines()
    for line in sorted(recs, key=lambda x: json.loads(x)['H']):
        rec = json.loads(line)
        if rec.get('T') != 1:
            continue
        H = rec['H']
        D = H + 1
        l = (1, D, D)
        src = eval(rec['sources'], {'Fraction': F}) if rec['sources'] != 'None' else []
        # htk.theta labelling: vertex 0 = w, interior 1.. along paths A, B, C, root last; same edge order/orientation.
        lam = {'w': src[0] if src else []}
        idx = 1
        for k in (1, 2, 3):
            for j in range(1, l[k - 1]):
                lam[(k, j)] = src[idx]
                idx += 1
        cf = closed_form_t1(l, lam, H)
        num, _ = rec['value_htk'].split('*pi =')[0], None
        exact = F(num.split('*pi')[0])
        pos = mp.mpf(rec['value_pos'].replace('np.float64(', '').rstrip(')'))
        sgn = int(rec['sign'])            # K_pos = sign * K_htk (calc:controls)
        ok = (cf == exact) and abs(pos - sgn * mp.mpf(cf.numerator) / cf.denominator * mp.pi) < 1e-11
        tally('U6a calc:controls position-space theta(1,D,D), (0,1)..(5,1)', ok)
        print('  U6a (%d,1) theta(1,%d,%d): closed form %s pi, htk %s, sign %d, position space %s'
              % (H, D, D, cf, rec['value_htk'].split(' =')[0], sgn, rec['value_pos']))


def check_U6b():
    H = 2
    w = lambda a, b: a[0] * b[1] - a[1] * b[0]  # noqa: E731
    for _ in range(3):
        for l, c, slots in (((1, 3, 3), F(-1, 20), [(2, 1), (2, 2), (3, 1), (3, 2)]),
                            ((2, 2, 3), F(1, 30), [(1, 1), (2, 1), (3, 1), (3, 2)])):
            lam = rand_sources(l, H)
            p = [lam[sl] for sl in slots]
            edges, lab = theta_graph(l)
            r = evaluate(edges, H, 1, lam_list(l, lam, H))
            ok = closed_form_t1(l, lam, H) == c * w(p[0], p[1]) * w(p[2], p[3]) == r.value.get('pi^1', F(0))
            tally('U6b Paper II (2,1): K_133 = -(pi/20)[p0p1][p2p3], K_223 = (pi/30)[p0p1][p2p3]', ok)
    tally('U6b Paper II eq:o2 weights: K/|Aut| = (pi/240)(-3, 2)',
          (F(-1, 20) / aut_order((1, 3, 3)), F(1, 30) / aut_order((2, 2, 3))) == (F(-3, 240), F(2, 240)))


def check_U6c():
    for _ in range(3):
        lv = rq()
        lam = {(2, 1): [lv], (3, 1): [-lv], 'w': [rq()]}
        tally('U6c ht-d2 (1,1): K_Theta122 = (pi/3) l^2', closed_form_t1((1, 2, 2), lam, 1) == lv ** 2 / 3)


def main():
    t0 = time.time()
    for H in range(0, 5):
        for l in thetas_t1(H):
            check_U1(H, l)
            for _ in range(2):
                check_U2(H, l)
            for _ in range(3):
                check_U3(H, l)
            check_U4(H, l)
            for anomaly in (False, True):
                for _ in range(3):
                    check_U5(H, l, anomaly)
        print('H=%d done (%.1f s)' % (H, time.time() - t0))
    check_U6a()
    check_U6b()
    check_U6c()
    allok = True
    for key in sorted(counts):
        a, b = counts[key]
        print('%-86s %d/%d' % (key, a, b))
        allok &= (a == b)
    print('RESULT check_kernels_T1: %s  (%.1f s)' % ('PASS' if allok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
