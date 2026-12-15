"""nd_kernels: the (H,1) theta kernels three ways, exact.
  (a) thm:thetaT1 closed form (own implementation of Sp and the Gamma/factorial prefactor, coefficient of pi);
  (b) htk.kernel_exact (Definition def:kernel, engine);
  (c) cs-class shortcut K/pi = s c_1 D_theta (H = 4), D_theta Laplace form of k41_kernels.log;
      thm:omega2T1 Step 4 values K_133 = -(pi/20)[..][..], K_223 = (pi/30)[..][..] (H = 2).
Labels: htk.theta (w = 0, interior along paths A, B, C, root u = V-1); v_{k,j} = j-th interior vertex of path k."""
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations
from math import factorial, comb
from nd_lib import theta_graph, det, perm_sign
import htk

LOG = open(__file__.replace('.py', '.log'), 'w')
T0 = time.time()


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')


def br(vecs):
    H = len(vecs)
    return det([[vecs[c][r] for c in range(H)] for r in range(H)])


def Sp(a, b, c, H):
    t = H - len(a)
    tot = Fr(0)
    for T in combinations(range(len(c)), t):
        Tc = [j for j in range(len(c)) if j not in T]
        tot += perm_sign(list(T) + Tc) * br(a + [c[j] for j in T]) * br(b + [c[j] for j in Tc])
    return tot


def thetaT1_coef(l, lam_int, H):
    """coefficient of pi in K_Theta(lambda;0), thm:thetaT1 second line; lam_int[k] = list of vectors on path k."""
    lb = [H + 1 - lk for lk in l]
    sign = (-1) ** (comb(H, 2) + l[0] * l[1] + 1)
    pref = Fr(2 * factorial(H + 1), factorial(2 * H + 2))
    for k in range(3):
        pref *= Fr(factorial(2 * lb[k]), factorial(lb[k]) * factorial(l[k] - 1))
    return sign * pref * Sp(lam_int[0], lam_int[1], lam_int[2], H)


def gamma_form_check(l, H):
    """first line of thm:thetaT1 = second line (prefactor only, Gamma(m+1/2) = (2m)! sqrt(pi)/(4^m m!))."""
    lb = [H + 1 - lk for lk in l]
    def G(m):  # Gamma(m + 1/2)/sqrt(pi)
        return Fr(factorial(2 * m), 4 ** m * factorial(m))
    first = Fr(1, 2) * G(lb[0]) * G(lb[1]) * G(lb[2]) / (G(H + 1) * factorial(l[0] - 1) * factorial(l[1] - 1) * factorial(l[2] - 1))
    # first line has pi^{3/2}/pi^{1/2} = pi
    second = Fr(2 * factorial(H + 1), factorial(2 * H + 2))
    for k in range(3):
        second *= Fr(factorial(2 * lb[k]), factorial(lb[k]) * factorial(l[k] - 1))
    return first == second, first


KC = {(1, 5, 5): Fr(1, 5184), (2, 4, 5): Fr(-1, 9072), (3, 3, 5): Fr(1, 10080), (3, 4, 4): Fr(-1, 22680)}
DTH = {(1, 5, 5): [((1, 2, 3, 4), (5, 6, 7, 8), 1)], (2, 4, 5): [((1, 2, 3, 4), (5, 6, 7, 8), 1)],
       (3, 3, 5): [((1, 2, 3, 4), (5, 6, 7, 8), 1)],
       (3, 4, 4): [((1, 2, 3, 4), (5, 6, 7, 8), 1), ((1, 2, 3, 5), (4, 6, 7, 8), -1), ((1, 2, 4, 5), (3, 6, 7, 8), 1)]}
H2 = {(1, 3, 3): (Fr(-1, 20), ((1, 2), (3, 4))), (2, 2, 3): (Fr(1, 30), ((1, 2), (3, 4)))}   # thm:omega2T1 Step 4

rng = random.Random(41)
for H, shapes in [(2, [(1, 3, 3), (2, 2, 3)]), (4, [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)])]:
    log('## H = %d' % H)
    for l in shapes:
        V, edges, interior = theta_graph(l)
        G, ints = htk.theta(*l)
        okg, pre = gamma_form_check(l, H)
        res = []
        for trial in range(3):
            lam = [[rng.randint(-5, 5) for _ in range(H)] for _ in range(V - 1)]
            if trial == 2:
                lam[0] = [0] * H                      # anomaly kinematics: lambda_w = 0
            full = lam + [[-sum(v[i] for v in lam) for i in range(H)]]
            lam_int = [[full[v] for v in interior[k]] for k in range(3)]
            a = thetaT1_coef(l, lam_int, H)
            Kx = htk.kernel_exact(G, lam, T=1, check=1)
            b = Kx.coeff(1)
            if H == 4:
                Dth = sum(s * br([full[u] for u in I]) * br([full[u] for u in J]) for I, J, s in DTH[l])
                c = KC[l] * Dth
            else:
                cf, (I, J) = H2[l]
                c = cf * br([full[u] for u in I]) * br([full[u] for u in J])
            res.append((a == b == c, a))
        log('theta%s: Gamma line = factorial line: %s (prefactor %s pi);  closed form = htk.kernel_exact = cs/omega2T1 value: %s;  values/pi: %s'
            % (l, okg, pre, [r[0] for r in res], [str(r[1]) for r in res]))
log('# done in %.1f s' % (time.time() - T0))
