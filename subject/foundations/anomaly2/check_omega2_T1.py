"""Check (c') at T=1: assembly of omega_2 (thm:omega2T1); exact rationals.

O1  H = 1: sum_{tau in S_2} sgn(tau) K_{Theta_122}(lam_tau) f_Theta(x_tau) = 0 for gl_2, gl_3, sl_2, sl_3, so_4;
    control: the unsigned sum is nonzero
O2  H = 2, sl_N with kappa = tr (N = 2, 3, 4): f_Theta (definition in thm:omega2) against the Paper II colour tensors
    W_133, W_223 (notes/5d-cs-all-orders/sections/two_loop.tex eq:complete-theta-colors), slots in label order
O3  H = 2: omega_2 / N_2^(1) from the definition (sum over Theta, tau in S_4, K from evaluate()) equals
    (pi/240) sum_tau sgn(tau) [l_t1 l_t2][l_t3 l_t4] (-3 f_133 + 2 f_223)(x_tau); nonzero at random points (sl_2, sl_3, gl_2)
"""
import sys
import os
import time
import random
import itertools
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'code'))
sys.path.insert(0, os.path.join(REPO, 'subject', 'evaluator'))
sys.path.insert(0, HERE)
from theta_lib import theta_graph, lam_list, closed_form_t1, perm_sign, aut_order, det  # noqa: E402
from check_enum_T1 import thetas_t1  # noqa: E402
from evaluate import evaluate  # noqa: E402

rng = random.Random(1412202601)
counts = {}


def tally(key, ok):
    a, b = counts.get(key, (0, 0))
    counts[key] = (a + bool(ok), b + 1)
    return ok


def inv(M):
    n = len(M)
    A = [list(map(F, M[i])) + [F(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


class Lie:
    """Matrix Lie algebra with basis E_a, kappa = tr; f(a,b,c) = tr(a[b,c])."""

    def __init__(self, name, basis):
        self.name = name
        self.E = [np.array(B, dtype=object) for B in basis]
        d = len(self.E)
        self.G = [[F(np.trace(self.E[a].dot(self.E[b]))) for b in range(d)] for a in range(d)]
        self.Ginv = inv(self.G)
        self.d = d
        Fl = np.zeros((d, d, d), dtype=object)
        for a in range(d):
            for b in range(d):
                cm = self.E[b].dot(self.E[0] * 0)
                for c in range(d):
                    cm = self.E[b].dot(self.E[c]) - self.E[c].dot(self.E[b])
                    Fl[a, b, c] = F(np.trace(self.E[a].dot(cm)))
        self.F = Fl
        Gi = np.array(self.Ginv, dtype=object)
        self.Fup = np.einsum('ad,be,cf,def->abc', Gi, Gi, Gi, Fl)

    def coords(self, Y):
        tr = [F(np.trace(self.E[b].dot(Y))) for b in range(self.d)]
        return [sum(self.Ginv[a][b] * tr[b] for b in range(self.d)) for a in range(self.d)]

    def ad(self, X):
        cols = [self.coords(X.dot(self.E[b]) - self.E[b].dot(X)) for b in range(self.d)]
        return np.array([[cols[b][a] for b in range(self.d)] for a in range(self.d)], dtype=object)

    def rand(self):
        return sum((rng.randint(-3, 3) * Eb for Eb in self.E), self.E[0] * 0)


def gl(N):
    return Lie('gl%d' % N, [[[int(r == i and c == j) for c in range(N)] for r in range(N)] for i in range(N) for j in range(N)])


def sl(N):
    B = [[[int(r == i and c == j) for c in range(N)] for r in range(N)] for i in range(N) for j in range(N) if i != j]
    B += [[[int(r == c == i) - int(r == c == i + 1) for c in range(N)] for r in range(N)] for i in range(N - 1)]
    return Lie('sl%d' % N, B)


def so4():
    N = 4
    return Lie('so4', [[[int(r == i and c == j) - int(r == j and c == i) for c in range(N)] for r in range(N)]
                       for i in range(N) for j in range(i + 1, N)])


def f_theta(g, l, xs):
    """f_Theta(x) = sum f(t^a,t^b,t^c) f(R1 t_a, R2 t_b, R3 t_c), R_k = ad_{x_{k,1}} ... ad_{x_{k,l_k-1}}; xs in slot (label) order."""
    it = iter(xs)
    Rs = []
    for lk in l:
        R = np.array([[F(int(a == b)) for b in range(g.d)] for a in range(g.d)], dtype=object)
        for _ in range(lk - 1):
            R = R.dot(g.ad(next(it)))
        Rs.append(R)
    return np.einsum('abc,da,eb,fc,def->', g.Fup, Rs[0], Rs[1], Rs[2], g.F)


def tr(*Ms):
    P = Ms[0]
    for M in Ms[1:]:
        P = P.dot(M)
    return F(np.trace(P))


def W133(X, N):
    X0, X1, X2, X3 = X
    return (2 * tr(X0, X1, X2, X3) + (2 + N * N) * tr(X0, X1, X3, X2) - 4 * tr(X0, X2, X1, X3)
            + (2 + N * N) * tr(X0, X2, X3, X1) - 4 * tr(X0, X3, X1, X2) + 2 * tr(X0, X3, X2, X1)
            + 6 * N * tr(X0, X1) * tr(X2, X3))


def W223(X, N):
    X0, X1, X2, X3 = X
    return (-2 * tr(X0, X1, X2, X3) - 2 * tr(X0, X1, X3, X2) + 4 * tr(X0, X2, X1, X3) - 2 * tr(X0, X2, X3, X1)
            + 4 * tr(X0, X3, X1, X2) - 2 * tr(X0, X3, X2, X1) - 4 * N * tr(X0, X1) * tr(X2, X3)
            + 2 * N * tr(X0, X2) * tr(X1, X3) + 2 * N * tr(X0, X3) * tr(X1, X2))


def slots(l):
    edges, lab = theta_graph(l)
    return [key for key in sorted((k for k in lab if k not in ('w', 'u')), key=lambda k: lab[k])]


def rand_lams(H, m):
    lams = [[F(rng.randint(-6, 6)) for _ in range(H)] for _ in range(m - 1)]
    lams.append([-sum(v[i] for v in lams) for i in range(H)])
    return lams


def kernel(l, H, lamv, use_eval=False):
    lam = {s: lamv[i] for i, s in enumerate(slots(l))}
    lam['w'] = [F(0)] * H
    cf = closed_form_t1(l, lam, H)
    if use_eval:
        edges, lab = theta_graph(l)
        r = evaluate(edges, H, 1, lam_list(l, lam, H))
        assert r.kind == 'exact' and r.value.get('pi^1', F(0)) == cf
    return cf


def omega_def(H, g, xs, lams, use_eval=False):
    """omega_2 / (pi N_2^(1)) by the definition."""
    tot = F(0)
    m = 2 * H
    for l in thetas_t1(H):
        s = F(0)
        for t in itertools.permutations(range(m)):
            K = kernel(l, H, [lams[t[i]] for i in range(m)], use_eval and t == tuple(range(m)))
            if K:
                s += perm_sign(list(t)) * K * f_theta(g, l, [xs[t[i]] for i in range(m)])
        tot += s / aut_order(l)
    return tot


def check_O1():
    for g in (gl(2), gl(3), sl(2), sl(3), so4()):
        for _ in range(2):
            xs = [g.rand() for _ in range(2)]
            lams = rand_lams(1, 2)
            om = omega_def(1, g, xs, lams, use_eval=True)
            K = kernel((1, 2, 2), 1, lams)
            unsigned = K * (f_theta(g, (1, 2, 2), xs) + f_theta(g, (1, 2, 2), xs[::-1]))
            tally('O1 H=1: omega_2 = 0 (gl2, gl3, sl2, sl3, so4)', om == 0)
            tally('O1 control: unsigned sum != 0', unsigned != 0)
            print('  O1 %s omega_2/(pi N) = %s, unsigned control = %s' % (g.name, om, unsigned))


def check_O2():
    for N in (2, 3, 4):
        g = sl(N)
        ratios = {}
        for _ in range(3):
            X = [g.rand() for _ in range(4)]
            for l, W in (((1, 3, 3), W133), ((2, 2, 3), W223)):
                a, b = f_theta(g, l, X), W(X, N)
                ratios.setdefault(l, set()).add(a / b if b != 0 else ('0' if a == 0 else 'inf'))
        ok = all(len(v) == 1 for v in ratios.values()) and ratios[(1, 3, 3)] == ratios[(2, 2, 3)]
        tally('O2 H=2, sl_N (N=2,3,4), kappa=tr: f_Theta = c W_Theta (Paper II), same c for both Theta', ok)
        print('  O2 sl%d f_Theta / W_Theta: %s' % (N, {k: sorted(map(str, v)) for k, v in ratios.items()}))


def check_O3():
    for g in (sl(2), sl(3), gl(2)):
        xs = [g.rand() for _ in range(4)]
        lams = rand_lams(2, 4)
        om = omega_def(2, g, xs, lams, use_eval=True)
        w = lambda a, b: a[0] * b[1] - a[1] * b[0]  # noqa: E731
        box = F(0)
        for t in itertools.permutations(range(4)):
            p = [lams[t[i]] for i in range(4)]
            xt = [xs[t[i]] for i in range(4)]
            box += perm_sign(list(t)) * w(p[0], p[1]) * w(p[2], p[3]) * (-3 * f_theta(g, (1, 3, 3), xt) + 2 * f_theta(g, (2, 2, 3), xt))
        box /= 240
        tally('O3 H=2: definition = (pi/240) sum sgn [..][..](-3 f_133 + 2 f_223)', om == box)
        tally('O3 H=2: omega_2 != 0 at a random point (sl2, sl3, gl2)', om != 0)
        print('  O3 %s omega_2/(pi N) = %s, boxed = %s' % (g.name, om, box))


def main():
    t0 = time.time()
    check_O1()
    print('O1 done (%.1f s)' % (time.time() - t0))
    check_O2()
    print('O2 done (%.1f s)' % (time.time() - t0))
    check_O3()
    allok = True
    for key in sorted(counts):
        a, b = counts[key]
        print('%-90s %d/%d' % (key, a, b))
        allok &= a == b
    print('RESULT check_omega2_T1: %s  (%.1f s)' % ('PASS' if allok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
