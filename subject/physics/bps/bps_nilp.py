"""Checks of Q~_0, Q~_1, Q~_2 (n4su2.py): LLC component formulas, Q^2 = 0 through hbar^2, translation covariance,
G-equivariance, on random words of the full complex (undifferentiated c kept) with jets."""
import random
import sys
import time
from fractions import Fraction as F

import n4su2 as N

t0 = time.time()
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 60
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all &= bool(ok)
    print("[%s] %s %s" % ("ok" if ok else "FAIL", name, extra), flush=True)


def add(*polys):
    out = {}
    for p in polys:
        for k, v in p.items():
            N.padd(out, k, v)
    return out


def neg(p):
    return {k: -v for k, v in p.items()}


def mono(*xs):
    s, k = N.ksort(xs)
    return {k: F(s)} if s else {}


L = N.lid
print("SIGMA (delta x_J/delta C = SIGMA theta^{J^c}):", {J: N.SIGMA[J] for J in range(8)})
report("SIGMA gamma^1 (J=1): -1 [LLC (-theta2 theta3)]", N.SIGMA[1] == -1)
report("SIGMA x_23 (J=6): +1 [LLC beta_1 = -x_23 -> -theta_1]", N.SIGMA[6] == 1)


# ------------------------------------------------------------ LLC eq-2-26, 2-27, 2-28
def eps_dd(D, xa, E, xb, n):
    """(d_{+a1..an} X^D)(d_+^{a1..an} Y^E) for letters with base (J) given by functions xa(p,q,col), xb(p,q,col)."""
    from math import comb
    out = {}
    for k in range(n + 1):
        c = comb(n, k) * (-1) ** (n - k)
        for key, v in mono(xa(k, n - k, D), xb(n - k, k, E)).items():
            N.padd(out, key, c * v)
    return out


def chain(n, As, D, E):
    for (D_, E_, v) in N.COLOUR[n].get(tuple(As), []):
        if (D_, E_) == (D, E):
            return v
    return 0


xc = lambda p, q, c: L(0, p, q, c)
x3 = lambda p, q, c: L(4, p, q, c)
okA = okB = okC = True
for A in range(3):
    for B in range(3):
        # eq-2-26 (LLC: C_ARD C_BRE = -C_ADR C_BRE): Q~_1(x^A_1 x^B_23) = -chain(1,(A,B),D,E) (d x^D_0)(d x^E_0)
        lhs = N.Qn(mono(L(1, 0, 0, A), L(6, 0, 0, B)), 1)
        rhs = {}
        for D in range(3):
            for E in range(3):
                cv = chain(1, (A, B), D, E)
                if cv:
                    for k, v in eps_dd(D, xc, E, xc, 1).items():
                        N.padd(rhs, k, -cv * v)
        okA &= lhs == rhs
        # eq-2-27: Q~_1(x^A_23 x^B_13) = -(C_ARD C_BRE + C_BRD C_ARE) dx_0 dx_3 = +(chain(A,B) + chain(B,A)) dx^D_0 dx^E_3
        lhs = N.Qn(mono(L(6, 0, 0, A), L(5, 0, 0, B)), 1)
        rhs = {}
        for D in range(3):
            for E in range(3):
                cv = chain(1, (A, B), D, E) + chain(1, (B, A), D, E)
                if cv:
                    for k, v in eps_dd(D, xc, E, x3, 1).items():
                        N.padd(rhs, k, cv * v)
        okB &= lhs == rhs
for A1 in range(3):
    for A2 in range(3):
        for A3 in range(3):
            lhs = N.Qn(mono(L(6, 0, 0, A1), L(5, 0, 0, A2), L(3, 0, 0, A3)), 2)
            rhs = {}
            from itertools import permutations
            As = (A1, A2, A3)
            for D in range(3):
                for E in range(3):
                    cv = sum(chain(2, tuple(As[i] for i in sg), D, E) for sg in permutations(range(3)))
                    if cv:
                        for k, v in eps_dd(D, xc, E, xc, 2).items():
                            N.padd(rhs, k, -F(1, 24) * cv * v)
            okC &= lhs == rhs
report("LLC eq-2-26 (Konishi anomaly): Q~_1(x^A_1 x^B_23) = C_ARD C_BRE (d x^D_0)(d_+^a x^E_0), coefficient 1", okA)
report("LLC eq-2-27: Q~_1(x^A_23 x^B_13) = -(C_ARD C_BRE + C_BRD C_ARE)(d x^D_0)(d_+^a x^E_3)", okB)
report("LLC eq-2-28: Q~_2(x_23 x_13 x_12) = -(1/24) sum_sigma ccc (dd x_0)(dd x_0)", okC)

# Konishi singlet, physical normalization (LLC conventions; norm_konishi.log line (e)):
# Q_1 = Q~_1/(64 pi^2); x_1 = gamma^1, x_23 = -beta_1, x_0 = i g c  =>  Q_1(g_AB gamma^1A beta_1^B) = -Q~_1(g x_1 x_23)/(64 pi^2)
K1 = {}
for A in range(3):
    for B in range(3):
        if N.G[A][B]:
            for k, v in mono(L(1, 0, 0, A), L(6, 0, 0, B)).items():
                N.padd(K1, k, N.G[A][B] * v)
QK = N.Qn(K1, 1)
gdc = {}
for D in range(3):
    for E in range(3):
        if N.G[D][E]:
            for k, v in eps_dd(D, xc, E, xc, 1).items():
                N.padd(gdc, k, N.G[D][E] * v)
ratio = None
for k, v in QK.items():
    r = v / gdc[k]
    ratio = r if ratio is None else ratio
    if r != ratio:
        ratio = 'mismatch'
        break
print("Q~_1(g_AB x^A_1 x^B_23) = %s * g_DE (d x^D_0)(d x^E_0)" % ratio)
# compact basis: g_AB -> delta_AB, sum_R C_ARD C_ARE = T(adj) delta_DE = 2 delta_DE, so Q~_1(gamma.x_23) = 2 delta (dx)(dx)
report("Konishi singlet: ratio = T(adj) = 2 (sum_A C_ARD C_ARE = 2 delta_DE for SU(2))", ratio == 2)
print("  => Q_1(gamma^1 . beta_1) = -2 (dx_0 . dx_0)/(64 pi^2) = -2 (ig)^2 (dc.dc)/(64 pi^2) = (g^2/(32 pi^2)) (d_{+a}c^D)(d_+^a c^D)"
      "  [norm_konishi.log (e): g^2/(32 pi^2)]")


# ------------------------------------------------------------ random words
def rand_letter(maxjet):
    J = random.randrange(8)
    p = random.randrange(maxjet + 1)
    q = random.randrange(maxjet + 1)
    return L(J, p, q, random.randrange(3))


def rand_word(Y, maxjet):
    while True:
        s, m = N.ksort([rand_letter(maxjet) for _ in range(Y)])
        if s:
            return m


Q0f = lambda v: N.Q0(v, rel=False)
Q1 = lambda v: N.Qn(v, 1)
Q2 = lambda v: N.Qn(v, 2)
stats = {"Q0Q0": [0, 0], "Q0Q1+Q1Q0": [0, 0], "Q0Q2+Q1Q1+Q2Q0": [0, 0], "Q0Q2+Q2Q0 alone": [0, 0], "Q1Q1 alone": [0, 0],
         "transl": [0, 0], "equiv": [0, 0], "terms": 0}
for it in range(NW):
    Y = random.choice([2, 3, 3, 4, 4, 5])
    m = rand_word(Y, random.choice([0, 1, 2]))
    v = {m: F(1)}
    a = Q0f(Q0f(v))
    stats["Q0Q0"][0] += 1
    stats["Q0Q0"][1] += (not a)
    b = add(Q0f(Q1(v)), Q1(Q0f(v)))
    stats["Q0Q1+Q1Q0"][0] += 1
    stats["Q0Q1+Q1Q0"][1] += (not b)
    x02 = add(Q0f(Q2(v)), Q2(Q0f(v)))
    x11 = Q1(Q1(v))
    c = add(x02, x11)
    stats["Q0Q2+Q1Q1+Q2Q0"][0] += 1
    stats["Q0Q2+Q1Q1+Q2Q0"][1] += (not c)
    stats["Q0Q2+Q2Q0 alone"][0] += 1
    stats["Q0Q2+Q2Q0 alone"][1] += (not x02)
    stats["Q1Q1 alone"][0] += 1
    stats["Q1Q1 alone"][1] += (not x11)
    stats["terms"] += len(x11)
    for n, Qx in ((0, Q0f), (1, Q1), (2, Q2)):
        for d in N.D_TOT:
            t = add(Qx(N.apply(d, v)), neg(N.apply(d, Qx(v))))
            stats["transl"][0] += 1
            stats["transl"][1] += (not t)
        for d in (N.D_E, N.D_12, N.D_23, N.D_R, N.D_F, N.D_21, N.D_32, N.D_RL):
            t = add(Qx(N.apply(d, v)), neg(N.apply(d, Qx(v))))
            stats["equiv"][0] += 1
            stats["equiv"][1] += (not t)
    if not (not a and not b and not c):
        print("  word", m, "Q0Q0", len(a), "{Q0,Q1}", len(b), "order2", len(c), flush=True)
for k, (tot, good) in [(k, v) for k, v in stats.items() if k != "terms"]:
    print("  %-22s %d/%d zero" % (k, good, tot))
print("  Q1Q1 terms (sum over words, nonzero control):", stats["terms"])
report("Q~_0^2 = 0", stats["Q0Q0"][0] == stats["Q0Q0"][1])
report("{Q~_0, Q~_1} = 0", stats["Q0Q1+Q1Q0"][0] == stats["Q0Q1+Q1Q0"][1])
report("Q~_0Q~_2 + Q~_1^2 + Q~_2Q~_0 = 0", stats["Q0Q2+Q1Q1+Q2Q0"][0] == stats["Q0Q2+Q1Q1+Q2Q0"][1])
report("control: Q~_1^2 != 0 on some words", stats["Q1Q1 alone"][1] < stats["Q1Q1 alone"][0])
report("[Q~_n, d_tot] = 0, n = 0,1,2", stats["transl"][0] == stats["transl"][1])
report("[Q~_n, D] = 0, D in {gauge e, f; SU(3) E_12, E_23, E_21, E_32; SU(2)_R raising, lowering}", stats["equiv"][0] == stats["equiv"][1])

# relative normalization: kappa in Q~_0Q~_2 kappa + Q~_1^2 + kappa Q~_2Q~_0 = 0 forced
bad = {}
for it in range(NW):
    m = rand_word(random.choice([3, 4]), random.choice([0, 1]))
    v = {m: F(1)}
    x02 = add(Q0f(Q2(v)), Q2(Q0f(v)))
    x11 = Q1(Q1(v))
    for k in set(x02) | set(x11):
        a, b = x02.get(k, 0), x11.get(k, 0)
        if a:
            bad[-b / a] = bad.get(-b / a, 0) + 1
print("  kappa = -[Q1Q1]/[Q0Q2+Q2Q0] over coefficients:", dict(sorted(bad.items())))
report("kappa forced = 1 (fan normalization 1/((n!)^3(n+1)), metric g = -2 kappa_std)", list(bad) == [1])
print("all checks:", ok_all, " wall %.1f s" % (time.time() - t0))
sys.exit(0 if ok_all else 1)
