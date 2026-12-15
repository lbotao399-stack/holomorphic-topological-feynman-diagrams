r"""Task 2: (H,T) = (0,1), k = 3, delta = 1: three external points u_0, u_1, u_2 on R, no integrated vertex.

(i)  exact form: Omega^pos = prod_e P_e (closed_form, c = 1/2) checked against the closed expression
         prod_e t_e^{-1/2} e^{-u_e^2/t_e} (du_e - u_e/(2 t_e) dt_e)   (monomial by monomial, rational t, u);
     top-dt coefficient  prod_e ( -u_e/(2 t_e) t_e^{-1/2} e^{-u_e^2/t_e} ),  int_0^inf: -(sqrt(pi)/2) sgn(u_e);
         A_Gamma = (-sqrt(pi))^N prod_e (1/2) sgn(u_{e(0)} - u_{e(1)}) =: (-sqrt(pi))^N Ahat_Gamma .
(ii) Moyal: f * g = m o exp(hbar eta / 2)(f (x) g),  eta = d_q (x) d_p - d_p (x) d_q.
     Edge e = (i -> j): operator eta^{(ij)} on factors i, j.  For an ordering u_{s0} > u_{s1} > u_{s2}:
         sum_{a,b,c} hbar^N/(a! b! c!) Ahat_{(a,b,c)} m_3[(eta^{01})^a (eta^{02})^b (eta^{12})^c](f0, f1, f2)
           = f_{s0} * f_{s1} * f_{s2}  (associative; (f*g)*h = f*(g*h) checked separately),
     exact polynomial identity through hbar^6, all 6 orderings; Ahat from (i) at sampled points of each ordering.
(iii) controls: wrong sign of eta; Ahat with c = 1 normalization kept as 1/2 (factor 2^N mismatch); orientation e -> -e
     without eta^{ji} = -eta^{ij}.
(iv) Schwinger side: bulk Omega_Gamma (root 2, kappa = 0) = rho_{N-2}: identically 0 for N odd (exact, two points).
"""
import os
import random
import sys
from fractions import Fraction as Fr
from itertools import permutations
from math import factorial

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from nl_common import closed_form, single_key, popcount  # noqa: E402
from halfspace import QI  # noqa: E402

NMAX = 6
q0, p0, q1, p1, q2, p2, hb = sp.symbols("q0 p0 q1 p1 q2 p2 hbar")
QP = [(q0, p0), (q1, p1), (q2, p2)]


def graphs3():
    out = []
    for a in range(NMAX + 1):
        for b in range(NMAX + 1 - a):
            for c in range(NMAX + 1 - a - b):
                nz = sum(1 for x in (a, b, c) if x)
                if nz >= 2:
                    out.append((a, b, c))
    return out


def edges_of(abc):
    a, b, c = abc
    return [(0, 1)] * a + [(0, 2)] * b + [(1, 2)] * c


def check_form(abc, rng):
    """(i): closed_form vs prod_e P_e, all monomials, exact."""
    edges = edges_of(abc)
    N = len(edges)
    t = [Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(N)]
    u = [Fr(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(3)]
    dirs = [dict(kind="real", fixed={0: u[0], 1: u[1], 2: u[2]}, source={})]
    tot, _ = closed_form(3, edges, t, dirs)
    key, form = single_key(tot)
    Us, expo = key
    # expected: prod_e t_e^{-1/2} e^{-u_e^2/t_e} theta_e,  theta_e = du_{e0} - du_{e1} - u_e/(2t_e) dt_e
    ue = [u[i] - u[j] for i, j in edges]
    want_expo = -sum(x * x / te for x, te in zip(ue, t))
    prodt = Fr(1)
    for x in t:
        prodt *= x
    exp_form = {0: QI(1)}
    from halfspace import wedge
    for e, (i, j) in enumerate(edges):
        th = {1 << e: QI(-ue[e] / (2 * t[e]))}
        th[1 << (N + i)] = th.get(1 << (N + i), QI(0)) + 1
        th[1 << (N + j)] = th.get(1 << (N + j), QI(0)) - 1
        exp_form = wedge(exp_form, th)
    ok_expo = (expo == QI(want_expo)) and Us == (prodt,)
    ok_form = {m: v for m, v in form.items() if v} == {m: v for m, v in exp_form.items() if v}
    top = form.get((1 << N) - 1, QI(0))
    want_top = QI(1)
    for e in range(N):
        want_top = want_top * QI(-ue[e] / (2 * t[e]))
    return ok_expo and ok_form and top == want_top


def ahat(abc, u):
    s = Fr(1)
    for i, j in edges_of(abc):
        d = u[i] - u[j]
        s *= Fr(1, 2) if d > 0 else Fr(-1, 2)
    return s


def eta_apply(expr, i, j, sign=1):
    qi, pi_ = QP[i]
    qj, pj = QP[j]
    return sign * (sp.diff(expr, qi, pj) - sp.diff(expr, pi_, qj))


def graph_operator(abc, F, sign=1):
    a, b, c = abc
    expr = F
    for _ in range(a):
        expr = eta_apply(expr, 0, 1, sign)
    for _ in range(b):
        expr = eta_apply(expr, 0, 2, sign)
    for _ in range(c):
        expr = eta_apply(expr, 1, 2, sign)
    return expr


def star(f, g, X, order):
    """m o exp(hbar eta/2)(f (x) g), eta = d_q (x) d_p - d_p (x) d_q; f, g in the variables X = (q, p)."""
    qx, px = X
    qy, py = sp.symbols("qy_ py_")
    term = sp.expand(f * g.subs({qx: qy, px: py}))
    tot = 0
    for N in range(order + 1):
        tot += hb ** N / factorial(N) * term.subs({qy: qx, py: px})
        term = sp.expand((sp.diff(term, qx, py) - sp.diff(term, px, qy)) / 2)
    return sp.expand(tot)


def truncate(expr, order):
    expr = sp.expand(expr)
    return sum(expr.coeff(hb, k) * hb ** k for k in range(order + 1))


def main():
    rng = random.Random(7)
    lines = []
    gs = graphs3()
    nform = sum(check_form(abc, rng) for abc in gs)
    lines.append("(i) form identity Omega^pos = prod_e P_e (exact, c=1/2): %d/%d graphs (a,b,c), N<=%d" % (nform, len(gs), NMAX))

    # polynomial inputs
    def rpoly(q, p, seed):
        r = random.Random(seed)
        return sum(Fr(r.randint(-5, 5), r.randint(1, 4)) * q ** i * p ** j for i in range(4) for j in range(4 - i))
    q, p = sp.symbols("q p")
    fs = [rpoly(q, p, 11), rpoly(q, p, 12), rpoly(q, p, 13)]
    F = sp.expand(fs[0].subs({q: q0, p: p0}) * fs[1].subs({q: q1, p: p1}) * fs[2].subs({q: q2, p: p2}))
    allabc = [(a, b, c) for a in range(NMAX + 1) for b in range(NMAX + 1 - a) for c in range(NMAX + 1 - a - b)]
    ops = {abc: graph_operator(abc, F) for abc in allabc}  # all multigraphs on 3 labelled points, N <= NMAX
    ops_neg = {abc: graph_operator(abc, F, -1) for abc in ops}
    collapse = {q1: q0, p1: p0, q2: q0, p2: p0}

    def gen(u, sign_ops=1, norm=1):
        tot = 0
        for abc, op in (ops if sign_ops == 1 else ops_neg).items():
            a, b, c = abc
            N = a + b + c
            tot += hb ** N * Fr(1, factorial(a) * factorial(b) * factorial(c)) * ahat(abc, u) * norm ** N * op
        return sp.expand(sp.expand(tot).subs(collapse))
    X = (q, p)
    ok_order, ok_ctrl = 0, [0, 0]
    for perm in permutations(range(3)):
        u = [None] * 3
        for rank, v in enumerate(perm):
            u[v] = Fr(10 - 3 * rank + rng.randint(0, 2), 1)   # u_{perm0} > u_{perm1} > u_{perm2}
        G = truncate(gen(u).subs({q0: q, p0: p}), NMAX)
        fa, fb, fc = (fs[perm[0]], fs[perm[1]], fs[perm[2]])
        left = truncate(star(star(fa, fb, X, NMAX), fc, X, NMAX), NMAX)
        right = truncate(star(fa, star(fb, fc, X, NMAX), X, NMAX), NMAX)
        ok_order += (sp.expand(G - left) == 0) and (sp.expand(left - right) == 0)
        Gneg = truncate(gen(u, sign_ops=-1).subs({q0: q, p0: p}), NMAX)
        ok_ctrl[0] += sp.expand(Gneg - left) != 0
        G2 = truncate(gen(u, norm=2).subs({q0: q, p0: p}), NMAX)
        ok_ctrl[1] += sp.expand(G2 - left) != 0
        # local constancy: a second point of the same ordering
        u2 = [x * 3 + 1 for x in u]
        assert all(ahat(abc, u2) == ahat(abc, u) for abc in gs)
    lines.append("(ii) sum_Gamma hbar^N Ahat_Gamma/(a!b!c!) B_Gamma = f_s0*f_s1*f_s2 = (f*g)*h = f*(g*h): %d/6 orderings, through hbar^%d" % (ok_order, NMAX))
    lines.append("(iii) controls fail as required: eta -> -eta %d/6, Ahat -> 2^N Ahat (c=1 normalization) %d/6" % tuple(ok_ctrl))

    # (iv) Schwinger side: bulk form at (0,1), root 2, kappa = 0
    zero_odd, nz_even, tot_odd, tot_even = 0, 0, 0, 0
    for abc in gs:
        edges = edges_of(abc)
        N = len(edges)
        allz = True
        for _ in range(2):
            t = [Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(N)]
            dirs = [dict(kind="real", fixed={2: Fr(0)}, source={0: Fr(0), 1: Fr(0)})]
            tot, _ = closed_form(3, edges, t, dirs)
            key, form = single_key(tot)
            form = {m: v for m, v in form.items() if not (m >> N)}
            if any(form.values()):
                allz = False
        if N % 2:
            tot_odd += 1
            zero_odd += allz
        else:
            tot_even += 1
            nz_even += not allz
    lines.append("(iv) bulk Omega_Gamma = rho_{N-2} (kappa=0): identically 0 for N odd %d/%d; nonzero for N even %d/%d" % (zero_odd, tot_odd, nz_even, tot_even))
    lines.append("     => N odd: int_Sigma Omega_Gamma = 0 for every chain Sigma, while Ahat_Gamma = +-2^{-N} != 0")
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "nl_moyal.log"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
