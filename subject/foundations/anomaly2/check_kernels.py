"""Check (b): Theorem B (closed-form theta kernel), step by step and against evaluate(), H = 1..5; exact rationals.

S1 currents  I_k = p_k Lambda - sigma_k            (network solve at random t, lambda)
S2 cycle sign sgn det(B^T;C) = (-1)^{m2}, |det| = l1 l2 + l1 l3 + l2 l3   (C rows P1-P3, P2-P3)
S3 orientation dt = (-1)^{m1+m3} (pos.) dR dp1 dp2 dx   (Jacobian of t(R,p,x) at random points)
S4 Jacobian  det J(p,s) = (-1)^{m1+m3+n1 l2} p1^n1 p2^n2 p3^n3 B(Lambda(s))   (random p, s, lambda)
S5 averages  int_{prod simplices} B(Lambda) ds = B(Lbar) / (m1! m2! m3!)  (exact polynomial integration);
             control: single split terms T are not averaged by their means (covariance present)
S6 values    closed form = evaluate(edges,H,0,lam), general sources and anomaly sources (lam_w = lam_u = 0)
S7 literature Budzik-Gaiotto-Kulp-Williams-Wu-Yu arXiv:2207.14321 eq. (96) = -K_htk (bitriangle, lex order)
"""
import sys
import os
import time
import random
from fractions import Fraction as F
from itertools import combinations
from math import factorial
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'code'))
sys.path.insert(0, os.path.join(REPO, 'subject', 'evaluator'))
sys.path.insert(0, HERE)
from theta_lib import (theta_graph, thetas, closed_form, lam_list, det, bracket, perm_sign,  # noqa: E402
                       split_pairing, lambda_bar)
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
            last = inner[-1]
            lam[last] = [-sum(lam[k][i] for k in inner[:-1]) for i in range(H)]
    else:
        lam['w'] = [rq() for _ in range(H)]
    return lam


def solve(M, b):
    """Exact solve M x = b (Fractions)."""
    n = len(M)
    A = [list(map(F, M[i])) + [F(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def network_currents(l, lam, t, H):
    """y_e (H-vectors) by Definition def:network: Lambda = B^T t^-1 B, y = t^-1 B Lambda^-1 lam."""
    edges, lab = theta_graph(l)
    nv = len(lab)
    inv = {v: key for key, v in lab.items()}
    B = [[(1 if v == e[0] else 0) - (1 if v == e[1] else 0) for v in range(nv - 1)] for e in edges]
    L = [[sum(F(B[e][a] * B[e][b]) / t[e] for e in range(len(edges))) for b in range(nv - 1)] for a in range(nv - 1)]
    y = [[F(0)] * H for _ in edges]
    for i in range(H):
        phi = solve(L, [lam[inv[v]][i] for v in range(nv - 1)])
        for e in range(len(edges)):
            y[e][i] = sum(B[e][v] * phi[v] for v in range(nv - 1)) / t[e]
    return y


def coords(l, t):
    """(p, x) of Step 3 from edge times t (standard edge order)."""
    off, T, x = 0, [], []
    for lk in l:
        te = t[off:off + lk]
        Tk = sum(te)
        T.append(Tk)
        x.append([sum(te[:j]) / Tk for j in range(1, lk)])
        off += lk
    g = [1 / Tk for Tk in T]
    G = sum(g)
    return [gk / G for gk in g], x


def check_S1(H, l):
    lam = rand_sources(l, H)
    t = [F(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(2 * H + 1)]
    y = network_currents(l, lam, t, H)
    p, x = coords(l, t)
    sig = [[sum(F(lam[(k, j)][i]) * (1 - x[k - 1][j - 1]) for j in range(1, l[k - 1])) for i in range(H)]
           for k in (1, 2, 3)]
    Lam = [F(lam['w'][i]) + sum(sig[k][i] for k in range(3)) for i in range(H)]
    first = [0, l[0], l[0] + l[1]]
    ok = all(y[first[k]][i] == p[k] * Lam[i] - sig[k][i] for k in range(3) for i in range(H))
    return tally('S1 currents', ok)


def check_S2(H, l):
    edges, lab = theta_graph(l)
    nv, N = len(lab), len(edges)
    BT = [[(1 if v == e[0] else 0) - (1 if v == e[1] else 0) for e in edges] for v in range(nv - 1)]
    C = []
    for r in (1, 2):
        row = []
        for k, lk in enumerate(l, start=1):
            row += [1 if k == r else (-1 if k == 3 else 0)] * lk
        C.append(row)
    d = det(BT + C)
    l1, l2, l3 = l
    ok = (d > 0) == ((l2 - 1) % 2 == 0) and abs(d) == l1 * l2 + l1 * l3 + l2 * l3
    return tally('S2 cycle sign', ok)


def check_S3(H, l):
    m = [lk - 1 for lk in l]
    Rs = sp.Symbol('R')
    xs = [[sp.Symbol('x%d_%d' % (k, j)) for j in range(m[k])] for k in range(3)]
    pk = [sp.Symbol('p1'), sp.Symbol('p2')]
    p3 = 1 - pk[0] - pk[1]
    P = [pk[0], pk[1], p3]
    tt = []
    for k in range(3):
        Tk = Rs / P[k]                       # g_k = p_k / R, T_k = 1/g_k
        pts = [0] + xs[k] + [1]
        tt += [Tk * (pts[j + 1] - pts[j]) for j in range(l[k])]
    var = [Rs, pk[0], pk[1]] + [v for k in range(3) for v in xs[k]]
    Jm = sp.Matrix([[sp.diff(ti, v) for v in var] for ti in tt])
    ok = True
    for _ in range(2):
        pv = [F(rng.randint(1, 5)), F(rng.randint(1, 5)), F(rng.randint(1, 5))]
        sv = sum(pv)
        sub = {Rs: sp.Rational(rng.randint(1, 9), rng.randint(1, 4)), pk[0]: sp.Rational(pv[0], sv),
               pk[1]: sp.Rational(pv[1], sv)}
        for k in range(3):
            vals = sorted(rng.sample(range(1, 50), m[k]))
            for j in range(m[k]):
                sub[xs[k][j]] = sp.Rational(vals[j], 50)
        dv = Jm.subs(sub).det()
        ok &= (sp.sign(dv) == (-1) ** (m[0] + m[2]))
    return tally('S3 orientation', ok)


def check_S4(H, l):
    m = [lk - 1 for lk in l]
    n = [H - lk for lk in l]
    lam = rand_sources(l, H)
    p1, p2 = F(rng.randint(1, 5), 7), F(rng.randint(1, 5), 11)
    p = [p1, p2, 1 - p1 - p2]
    s = {(k, j): rq(0, 9, 9) for k in (1, 2, 3) for j in range(1, l[k - 1])}
    Lam = [F(lam['w'][i]) + sum(s[key] * lam[key][i] for key in s) for i in range(H)]
    cols = [[Lam[i] for i in range(H)] + [F(0)] * H, [F(0)] * H + [Lam[i] for i in range(H)]]
    for k in (1, 2, 3):
        ck = (p[0] - (k == 1), p[1] - (k == 2))
        for j in range(1, l[k - 1]):
            v = lam[(k, j)]
            cols.append([ck[0] * F(v[i]) for i in range(H)] + [ck[1] * F(v[i]) for i in range(H)])
    dJ = det([[cols[c][r] for c in range(2 * H)] for r in range(2 * H)])
    V = [[lam[(k, j)] for j in range(1, l[k - 1])] for k in (1, 2, 3)]
    B = split_pairing([Lam] + V[0], [Lam] + V[1], V[2], H)
    sign = (-1) ** (m[0] + m[2] + n[0] * l[1])
    return tally('S4 Jacobian', dJ == sign * p[0] ** n[0] * p[1] ** n[1] * p[2] ** n[2] * B)


def simplex_integral(poly, svars):
    """int over 1 > s_1 > ... > s_m > 0 of poly (sympy), innermost s_m first."""
    expr = poly
    m = len(svars)
    for j in range(m - 1, -1, -1):
        upper = svars[j - 1] if j > 0 else 1
        expr = sp.integrate(expr, (svars[j], 0, upper))
    return sp.expand(expr)


def check_S5(H, l, control=False):
    m = [lk - 1 for lk in l]
    n = [H - lk for lk in l]
    lam = rand_sources(l, H)
    svars = {k: [sp.Symbol('s%d_%d' % (k, j)) for j in range(1, l[k - 1])] for k in (1, 2, 3)}
    Lam = [sp.Rational(lam['w'][i].numerator, lam['w'][i].denominator) +
           sum(svars[k][j - 1] * sp.Rational(lam[(k, j)][i].numerator, lam[(k, j)][i].denominator)
               for k in (1, 2, 3) for j in range(1, l[k - 1])) for i in range(H)]
    spl = lambda v: [sp.Rational(x.numerator, x.denominator) for x in v]  # noqa: E731
    V = [[spl(lam[(k, j)]) for j in range(1, l[k - 1])] for k in (1, 2, 3)]

    def sbracket(vs):
        return sp.Matrix([[vs[c][r] for c in range(H)] for r in range(H)]).det()

    terms = []
    for T in combinations(range(m[2]), n[0]):
        Tc = [j for j in range(m[2]) if j not in T]
        sg = perm_sign(list(T) + Tc)
        terms.append(sg * sbracket([Lam] + V[0] + [V[2][j] for j in T]) *
                     sbracket([Lam] + V[1] + [V[2][j] for j in Tc]))
    total = sp.expand(sum(terms))
    integ = total
    for k in (1, 2, 3):
        integ = simplex_integral(integ, svars[k])
    Lb = lambda_bar(l, lam, H)
    rhs = split_pairing([Lb] + [lam[(1, j)] for j in range(1, l[0])], [Lb] + [lam[(2, j)] for j in range(1, l[1])],
                        [lam[(3, j)] for j in range(1, l[2])], H) / (factorial(m[0]) * factorial(m[1]) * factorial(m[2]))
    ok = tally('S5 averages', sp.Rational(rhs.numerator, rhs.denominator) == integ)
    if control:
        # one split term: average != value at the mean when two path-3 variables meet
        cov = False
        for term in terms:
            it = sp.expand(term)
            for k in (1, 2, 3):
                it = simplex_integral(it, svars[k])
            mean_sub = {svars[k][j - 1]: sp.Rational(l[k - 1] - j, l[k - 1]) for k in (1, 2, 3)
                        for j in range(1, l[k - 1])}
            vol = sp.Rational(1, factorial(m[0]) * factorial(m[1]) * factorial(m[2]))
            cov |= (it != vol * term.subs(mean_sub))
        if len(terms) >= 2:
            tally('S5 control: |split| >= 2, single split term not mean-averaged', cov)
        print('   S5 control', l, 'split terms', len(terms), 'covariance in a single term:', cov)
    return ok


def operatope_96():
    """Bitriangle of 2207.14321 §4: vertices 1..4, edges (1,3),(1,4),(2,3),(2,4),(3,4), reference 4; H=2."""
    edges = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    ok = True
    for _ in range(4):
        lam = [[rq(), rq()] for _ in range(3)]
        w = lambda a, b: a[0] * b[1] - a[1] * b[0]  # noqa: E731
        P96 = F(1, 24) * w(lam[0], [lam[1][c] + 2 * lam[2][c] for c in (0, 1)]) * \
            w(lam[1], [lam[0][c] + 2 * lam[2][c] for c in (0, 1)])
        K = evaluate(edges, 2, 0, lam).value.get('1', F(0))
        # same graph in the standard labelling: w = 3 (index 2), u = 4; path1 = (3,4), path2 = 3-1-4, path3 = 3-2-4
        # standard labels (2,1)->vertex1, (3,1)->vertex2, w->vertex3; two reversed edges (+1 at H=2), even edge permutation
        cf = closed_form((1, 2, 2), {(2, 1): lam[0], (3, 1): lam[1], 'w': lam[2]}, 2)
        ok &= tally('S7 Operatope (96) = -K', P96 == -K == -cf)
    return ok


def main():
    t0 = time.time()
    for H in range(1, 6):
        for l in thetas(H):
            for _ in range(2):
                check_S1(H, l)
            check_S2(H, l)
            if H <= 4:
                check_S3(H, l)
            for _ in range(3):
                check_S4(H, l)
            if H <= 4:
                check_S5(H, l, control=(H >= 3))
            for anomaly in (False, True):
                for _ in range(3):
                    lam = rand_sources(l, H, anomaly)
                    edges, lab = theta_graph(l)
                    r = evaluate(edges, H, 0, lam_list(l, lam, H))
                    val = r.value.get('1', F(0)) if r.kind == 'exact' else None
                    cf = closed_form(l, lam, H)
                    key = 'S6 closed form = evaluate (%s sources)' % ('anomaly' if anomaly else 'general')
                    tally(key, val == cf and r.kind == 'exact')
                    if val != cf:
                        print("MISMATCH", H, l, anomaly, val, cf, r.method)
        print("H=%d done (%.1f s)" % (H, time.time() - t0))
    for H in (6, 7):
        for l in thetas(H):
            check_S2(H, l)
    operatope_96()
    allok = True
    for key in sorted(counts):
        a, b = counts[key]
        print("%-52s %d/%d" % (key, a, b))
        allok &= (a == b)
    print("RESULT check_kernels: %s  (%.1f s)" % ('PASS' if allok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
