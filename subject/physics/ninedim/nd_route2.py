"""nd_route2: analytic dictionary for a^2 (second route), each identity checked exhaustively.

(R1) pair determinant (heat edge e*, omitted propagator pair f<g, top row r):
     pdet(f,g) = (-1)^{e* - #({f,g} cap [0,e*))} (-1)^{f+g+1} C_fg,   C_fg = C_1f C_2g - C_1g C_2f.
     [Laplace on det[B^T;C] = #spanning trees: every cotree term = +1; root change r -> V-1: (-1)^{V-1-r}.]
(R2) row-sort sign: sorting the product rows (K: 0..H | P_f: all but a_f | top: 0..H) direction-major,
     times prod_f (-1)^{a_f} (interior products) = (-1)^{inv(a)}   [D = H+1 odd, 2D propagators].
(R3) moments: <tau_f tau_g>/4 C_fg = t_f t_g a_fg,  zbar^i_f zbar^i_g C_fg = 16 t_f t_g b^i_fg  (a, b: htk 2-form coefficients)
     => R~ = s_col (-1)^{C(N,2)+D} 16^H,  s_col = (-1)^{C(V,2)C(D,2)};  even H: R~ = (-1)^{H/2} 16^H.
(R4) tree: sum_s (-1)^s v(s) = 5 [x_0 x_1 x_2 x_3]  (r = 5, contracted leg q = -sum x);  Bdet = 1 for both top positions;
     D_Q = (1/2) v_H (-1)_xi 25 (4!)^2 sum_{S1} sgn [p_S1][p_S2] T k^{-1} T = -v_H (1/2){j,j}|_C   (c = 120).
(R5) theta Wick sign sigma_W by an independent Grassmann-monomial reordering (bubble sort), all thetas.
Assembly (H = 4, sl_3, cs-class values o'|_C = 81 det, (1/2){j,j}|_C = -20736 det):
     D_O = v_H^{-1} (-1)_xi sigma_W R~ (4pi)^{-9} pi sum_G |Aut|^{-1} alt(C_G K_G/pi),  sum_G |Aut|^{-1} alt(C_G K_G/pi) = sigma^{-1} o' = -o'.
"""
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, permutations
from math import comb
from nd_lib import theta_graph, cycle_matrix, pair_dets, det, parity, s_col, seq_table, edge_row

LOG = open(__file__.replace('.py', '.log'), 'w')
T0 = time.time()


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')
    LOG.flush()


SHAPES = {2: [(1, 3, 3), (2, 2, 3)], 4: [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)]}
R_NUM = {2: -256, 4: 65536}          # nd_face.log

# ---------------------------------------------------------------- (R1)
for H in (2, 4):
    for l in SHAPES[H]:
        V, edges, interior = theta_graph(l)
        N = len(edges)
        C = cycle_matrix(V, edges, interior)
        BT = [[(1 if edges[e][0] == v else 0) - (1 if edges[e][1] == v else 0) for e in range(N)] for v in range(V - 1)]
        ntrees = det(BT + C)
        cnt = bad = 0
        for es in range(N):
            for r in range(V):
                pd = pair_dets(V, edges, es, r)
                for (f, g), val in pd.items():
                    Cfg = C[0][f] * C[1][g] - C[0][g] * C[1][f]
                    pred = (-1) ** (es - sum(1 for x in (f, g) if x < es)) * (-1) ** (f + g + 1) * Cfg
                    cnt += 1
                    bad += pred != val
        log('(R1) H=%d theta%s: det[B^T;C] = %s = l_Al_B+l_Bl_C+l_Cl_A = %d;  pdet formula: %d/%d cases (all e*, r, pairs)'
            % (H, l, ntrees, l[0] * l[1] + l[1] * l[2] + l[2] * l[0], cnt - bad, cnt))

# ---------------------------------------------------------------- (R2)
for H in (2, 4):
    D = H + 1
    nP = 2 * D
    bad = n = 0
    for a, p, pairs in seq_table(nP, D):
        rows = list(range(D)) + [d for k in range(nP) for d in range(D) if d != a[k]] + list(range(D))
        key = sorted(range(len(rows)), key=lambda i: (rows[i], i))
        sg = parity(key) + sum(a)
        bad += (sg % 2) != p
        n += 1
    log('(R2) H=%d: row-sort sign x prod(-1)^{a_f} = (-1)^{inv(a)} on %d/%d sequences' % (H, n - bad, n))

# ---------------------------------------------------------------- (R3)
for H in (2, 4, 6, 8):
    D, V, N = H + 1, 2 * H + 2, 2 * H + 3
    Rf = s_col(V, D) * (-1) ** (comb(N, 2) + D) * 16 ** H
    log('(R3) H=%d: R~ = s_col (-1)^{C(N,2)+D} 16^H = %d = (-1)^{H/2} 16^H: %s;  nd_face: %s'
        % (H, Rf, Rf == (-1) ** (H // 2) * 16 ** H, R_NUM.get(H, '-')))

# ---------------------------------------------------------------- (R4)
rng = random.Random(4)


def br(vs):
    return det([[vs[c][i] for c in range(4)] for i in range(4)])


ok = 0
for trial in range(20):
    x = [[rng.randint(-5, 5) for _ in range(4)] for _ in range(4)]
    q = [-sum(v[i] for v in x) for i in range(4)]
    tot = 0
    for s in range(5):
        m = [None] * 5
        m[s] = q
        for leg, v in zip([i for i in range(5) if i != s], x):
            m[leg] = v
        tot += (-1) ** s * br(m[1:5])
    ok += tot == 5 * br(x)
D = 5
bd = []
for rv in (0, 1):
    rows = []
    for a_ in range(D):
        row = [0] * (2 * D)
        row[a_] += 1
        row[D + a_] -= 1
        rows.append(row)
    for a_ in range(D):
        row = [0] * (2 * D)
        row[rv * D + a_] = 1
        rows.append(row)
    bd.append(det(rows))
sw = {(s, s2): (-1 if parity([s, 5 + s2] + [i for i in range(10) if i not in (s, 5 + s2)]) else 1)
      for s in range(5) for s2 in range(5)}
fact = all(sw[(s, s2)] == (-1) ** (s + s2) for s in range(5) for s2 in range(5))
log('(R4) sum_s (-1)^s v(s) = 5[x0x1x2x3]: %d/20;  Bdet(top at 0,1) = %s;  Wick sw(s,s2) = (-1)^{s+s2}: %s;  '
    '(1/2)(-1)(25)(4!)^2 / (c^2/2) = %s' % (ok, bd, fact, Fr(-25 * 576, 2) / Fr(14400, 2)))

# ---------------------------------------------------------------- (R5)
def wick_sign_grassmann(l):
    """generators: half-edges and externals in vertex-major order; build the target word [pairs in edge order, externals]
    and bubble-sort the original word into it, counting transpositions of odd generators."""
    V, edges, interior = theta_graph(l)
    word = []
    for v in range(V):
        if 0 < v < V - 1:
            word.append(('x', v))
        word.extend(('h', e, end) for e in range(len(edges)) for end in (0, 1) if edges[e][end] == v)
    target = [('h', e, end) for e in range(len(edges)) for end in (0, 1)] + [('x', v) for v in range(1, V - 1)]
    pos = {g: i for i, g in enumerate(target)}
    arr = [pos[g] for g in word]
    swaps = 0
    for i in range(len(arr)):
        for j in range(len(arr) - 1 - i):
            if arr[j] > arr[j + 1]:
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
                swaps += 1
    return (-1) ** swaps


sig = {l: wick_sign_grassmann(l) for H in (2, 4) for l in SHAPES[H]}
log('(R5) sigma_W (bubble sort): %s' % sig)

# ---------------------------------------------------------------- assembly
H, vH = 4, 16
xi = -1
sW = sig[(1, 5, 5)]
assert all(sig[l] == sW for l in SHAPES[4])
Rt = s_col(10, 5) * (-1) ** (comb(11, 2) + 5) * 16 ** 4
o_det, q_det = Fr(81), Fr(-20736)                     # cs-class: cartan_detector.log / cartan_sl3_check.log (replayed)
DO = Fr(1, vH) * xi * sW * Rt * Fr(1, 4 ** 9) * (-o_det)  # x pi^{-8} det
DQ = -vH * q_det
a2 = -DO / DQ
log('Route 2 (H=4): D_O/det = %s pi^{-8};  D_Q/det = %s;  a^2 = -D_O/D_Q = %s pi^{-8} = 2^{-18}: %s' % (DO, DQ, a2, a2 == Fr(1, 2 ** 18)))
log('   N_2^(1) (thm:omega2T1, with F_c[A_test] = v_H c|_C xi..int chi):  v_H^{-2}(-1)_xi sigma_W R~ (4pi)^{-(2H+1)} = %s pi^{-9}'
    % (Fr(1, vH * vH) * xi * sW * Rt * Fr(1, 4 ** 9)))
log('   H=2 analogue: %s pi^{-5}' % (Fr(1, 16) * xi * sig[(1, 3, 3)] * (-256) * Fr(1, 4 ** 5)))
log('# done in %.1f s' % (time.time() - T0))
