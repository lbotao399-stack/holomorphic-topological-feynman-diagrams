#!/usr/bin/env python3
"""Absolute normalization of the one-loop (H+1)-gon anomaly at (H,0), H = 1..5.  See NORMALIZATION.md section 1.

Convention U (uniform): coordinates z^a = x^a + i y^a on C^H, complex orientation d^{2H}x = dx^1 dy^1 ... dx^H dy^H,
action int d^Hz ^ <beta, (dbar + rho(A)) gamma>, weight exp(S/hbar), heat kernel normalized by int d^Hz ^ K_t = 1,
K_t = sigma_H^{-1} (4 pi t)^{-H} exp(-|z|^2/4t) d^H zbar,  P = -int dt Q* K_t,  Q* = 4 sum_a d_a iota_{abar},  dbar P = K_eps - K_L.
Ordered heat wheel F_H: vertex volumes d^Hz_v (v < H) in front, edge forms in edge order of polygon(H+1), heat kernel on
edge j with Leibniz facet sign (-1)^{(H-1) j}, summed over j.

usage (REPO root): python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/norm_anomaly.py
stdout only (redirected to subject/physics/norm_anomaly.log); no file is written.
"""
import sys

sys.dont_write_bytecode = True
import random
import time
from fractions import Fraction as F
from itertools import permutations
from math import factorial
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
import htk  # noqa: E402
from htk.graph import polygon  # noqa: E402
from htk.linalg import det  # noqa: E402

T0 = time.time()
I, pi = sp.I, sp.pi
rng = random.Random(20261214)
OK = []


def check(name, cond):
    OK.append(bool(cond))
    print("  [%s] %s" % ("ok" if cond else "FAIL", name))


def parity(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1:])


def sigma(H):
    return (-1) ** (H * (H - 1) // 2) * (-2 * I) ** H


# ---------------------------------------------------------------- A. orientation and Bochner-Martinelli normalization
print("A. d^Hz ^ d^Hzbar = sigma_H d^{2H}x, Bochner-Martinelli kernel")
t, r = sp.symbols("t r", positive=True)
for H in range(1, 6):
    rows = []
    for a in range(H):
        rows.append([1 if j == 2 * a else (I if j == 2 * a + 1 else 0) for j in range(2 * H)])
    for a in range(H):
        rows.append([1 if j == 2 * a else (-I if j == 2 * a + 1 else 0) for j in range(2 * H)])
    s_ext = sp.Matrix(rows).det()
    xs = sp.symbols("x1:%d" % (2 * H + 1), real=True)
    k = (4 * pi * t) ** (-H) * sp.exp(-sum(v ** 2 for v in xs) / (4 * t))
    heat = sp.simplify(sp.diff(k, t) - sum(sp.diff(k, v, 2) for v in xs)) == 0
    radial = sp.integrate(t ** (-H - 1) * sp.exp(-r ** 2 / (4 * t)), (t, 0, sp.oo))
    # P = sigma^{-1} int dt (k_t/t) sum_a zbar^a iota_abar d^Hzbar ; (k_t/t) zbar = (4 pi t)^{-H} t^{-1} e^{..} zbar
    bm = sp.simplify(sigma(H) ** -1 * (4 * pi) ** (-H) * radial * r ** (2 * H))
    bm_formula = (-1) ** (H * (H + 1) // 2) * factorial(H - 1) / (2 * pi * I) ** H
    print("  H=%d sigma_H = %s ; P_{0,inf} = %s * sum_a (-1)^(a-1) zbar^a dzbar^[a]/|z|^{2H}" % (H, s_ext, bm))
    check("H=%d sigma_H = (-1)^{H(H-1)/2}(-2i)^H; heat equation d_t k = Delta_R k; BM coefficient = "
          "(-1)^{H(H+1)/2}(H-1)!/(2 pi i)^H" % H,
          sp.simplify(s_ext - sigma(H)) == 0 and heat and sp.simplify(bm - bm_formula) == 0)


# ---------------------------------------------------------------- B. antiholomorphic wedge, all facets
def wedge_facets(H, t, p):
    """raw coefficient of the edge forms (heat kernel on edge j, propagator numerators sum_a y^a iota_a d^Hzbar elsewhere)
    on dzbar_0^1..dzbar_0^H dzbar_1^1 .. dzbar_{H-1}^H (vertex-major); y = Kirchhoff currents."""
    G = polygon(H + 1)
    inc = G.incidence()
    U = sum(t)
    Q = [[sum(p[s][k] for s in range(e + 1)) for k in range(H)] for e in range(H + 1)]
    y = [[Q[e][k] - sum(F(t[j], U) * Q[j][k] for j in range(H + 1)) for k in range(H)] for e in range(H + 1)]

    def diff(e, k):
        return [w * int(i == k) for w in inc[e] for i in range(H)]

    vals = []
    for cut in range(H + 1):
        forms, fac = [], F(1)
        for e in range(H + 1):
            if e == cut:
                forms.extend(diff(e, k) for k in range(H))
                continue
            ye = y[e]
            h = next(i for i, a in enumerate(ye) if a)
            fac *= F((-1) ** h) / F(ye[h]) ** (H - 2)
            for k in range(H):
                if k != h:
                    forms.append([ye[h] * a - ye[k] * b for a, b in zip(diff(e, k), diff(e, h))])
        vals.append(fac * det(forms))
    return vals, y, U, inc


def solve(M, b):
    n = len(M)
    A = [[F(x) for x in row] + [F(v)] for row, v in zip(M, b)]
    for c in range(n):
        piv = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]
                A[i] = [x - f * yv for x, yv in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


print("B. Gaussian expectation, Kirchhoff currents, antiholomorphic wedge on every facet")
rH = {}
for H in range(1, 6):
    rs, gauss_ok, kir_ok = set(), True, True
    for trial in range(4):
        p = [[rng.randint(-6, 6) for _ in range(H)] for _ in range(H)]
        D = det([[p[v][i] for v in range(H)] for i in range(H)])
        if D == 0:
            continue
        p.append([-sum(c) for c in zip(*p)])
        t_ = [F(rng.randint(1, 40), rng.randint(1, 7)) for _ in range(H + 1)]
        vals, y, U, inc = wedge_facets(H, t_, p)
        # Kirchhoff: y_e - y_{e-1} = p_e, sum t y = 0
        kir_ok &= all(y[e][k] - y[e - 1][k] == p[e][k] for e in range(H + 1) for k in range(H))
        kir_ok &= all(sum(t_[e] * y[e][k] for e in range(H + 1)) == 0 for k in range(H))
        # Gaussian: L = B^T diag(1/4t) B, E[zbar] = L^{-1} lambda, y_e = E[zbar_e]/(4 t_e), det L = 4^{-H} U / prod t
        L = [[sum(F(inc[e][v] * inc[e][w]) / (4 * t_[e]) for e in range(H + 1)) for w in range(H)] for v in range(H)]
        prod_t = F(1)
        for x in t_:
            prod_t *= x
        gauss_ok &= det(L) == F(1, 4 ** H) * U / prod_t
        for k in range(H):
            zb = solve(L, [p[v][k] for v in range(H)])
            for e in range(H + 1):
                ze = sum(inc[e][v] * zb[v] for v in range(H))
                gauss_ok &= ze / (4 * t_[e]) == y[e][k]
        for j in range(H + 1):
            rs.add((-1) ** ((H - 1) * j) * vals[j] * U / (t_[j] * D))
    rH[H] = rs.pop() if len(rs) == 1 else None
    print("  H=%d: (-1)^{(H-1)j} wedge_j = r_H t_j Delta / U on all %d facets, r_H = %s" % (H, H + 1, rH[H]))
    check("H=%d Kirchhoff currents = <zbar_e>/(4 t_e) of the Gaussian, det L = 4^-H U/prod t, single r_H" % H,
          kir_ok and gauss_ok and rH[H] in (1, -1))

# ---------------------------------------------------------------- C. prefactor
print("C. scalar prefactor: (H+1) kernels sigma^-1 (4 pi t)^-H, numerators 4^H, Gaussian (pi^H/det L)^H, "
      "vertex recombination (-1)^{H^2(H-1)/2} sigma^H")
U_ = sp.Symbol("U", positive=True)
pref = {}
for H in range(1, 6):
    n = H
    order = [("z", v, a) for v in range(n) for a in range(H)] + [("zb", v, a) for v in range(n) for a in range(H)]
    target = []
    for v in range(n):
        target += [("z", v, a) for a in range(H)] + [("zb", v, a) for a in range(H)]
    vsign = parity([order.index(s) for s in target])
    total = (sigma(H) ** -(H + 1) * (4 * pi) ** (-H * (H + 1)) * 4 ** H * pi ** (H * H) * 4 ** (H * H) * U_ ** (-H)
             * vsign * sigma(H) ** H)
    pref[H] = sp.simplify(total * U_ ** H)
    expect = sigma(H) ** -1 * pi ** (-H) * (-1) ** (H * H * (H - 1) // 2)
    check("H=%d vertex recombination sign %+d = (-1)^{H^2(H-1)/2}; prefactor = sigma^-1 pi^-H (-1)^{H^2(H-1)/2} U^-H = %s U^-H"
          % (H, vsign, pref[H]), vsign == (-1) ** (H * H * (H - 1) // 2) and sp.simplify(pref[H] - expect) == 0)

# ---------------------------------------------------------------- D. facet integral
print("D. facet integral int_{[eps,inf)^H} eps dt/(eps+sum t)^{H+1} = 1/(H+1)!")
for H in range(1, 6):
    # integrate one variable at a time: int_1^inf ds (a+s)^-m = (a+1)^{1-m}/(m-1)
    coef, m = F(1), H + 1
    for _ in range(H):
        coef /= (m - 1)
        m -= 1
    val = coef / F(1 + H) ** m
    if H <= 3:
        s = sp.symbols("s1:%d" % (H + 1), positive=True)
        expr = (1 + sum(s)) ** (-(H + 1))
        for v in s:
            expr = sp.integrate(expr, (v, 1, sp.oo))
        sym_ok = sp.nsimplify(expr) == sp.Rational(1, factorial(H + 1))
    else:
        sym_ok = True
    check("H=%d facet integral = %s = 1/(H+1)!" % (H, val), val == F(1, factorial(H + 1)) and sym_ok)

# ---------------------------------------------------------------- E. F_H / K_H
print("E. ordered heat wheel F_H = (H+1) * prefactor * r_H * Delta/(H+1)! ; K_H = htk.kernel_exact(polygon(H+1)) = c_H Delta")
NF = {}
for H in range(1, 6):
    lam = None
    for _ in range(10):
        lam = [[rng.randint(-5, 5) for _ in range(H)] for _ in range(H)]
        D = det([[lam[v][i] for v in range(H)] for i in range(H)])
        if D:
            break
    cH = F(htk.kernel_exact(polygon(H + 1), lam, T=0, check=1)) / D
    FH = (H + 1) * pref[H] * rH[H] * sp.Rational(1, factorial(H + 1))
    NF[H] = sp.simplify(FH / sp.Rational(cH.numerator, cH.denominator))
    print("  H=%d c_H = %s ; F_H/Delta = %s ; N_F := F_H/K_H = %s ; N_F (2 pi i)^H = %s"
          % (H, cH, sp.simplify(FH), NF[H], sp.simplify(NF[H] * (2 * pi * I) ** H)))
    check("H=%d c_H = (-1)^H/H!, N_F = 1/(-2 pi i)^H, N_F c_H H! = 1/(2 pi i)^H" % H,
          cH == F((-1) ** H, factorial(H)) and sp.simplify(NF[H] - 1 / (-2 * pi * I) ** H) == 0
          and sp.simplify(NF[H] * sp.Rational(cH.numerator, cH.denominator) * factorial(H) - 1 / (2 * pi * I) ** H) == 0)

print("E'. source constants from N_F and each source's stated volume convention (per integrated vertex w, per edge 1/w)")
# LLC (H=2): Omega = 2 dx^{+.+} dx^{+.-}; Omega ^ dx^{-.+} dx^{-.-} = -8 d^4x_E (b-00919); with x^{-.+} = -conj(x^{+.-}),
# x^{-.-} = conj(x^{+.+}) one has Omega ^ d^2 x^- = 2 sigma_2 d^4x_c = 8 d^4x_c, so d^4x_E = -d^4x_c: w = -2.
# check the quaternionic reality structure: x = [[a, b], [-conj b, conj a]] has det = |a|^2 + |b|^2
a_, b_ = sp.symbols("a b")
qd = sp.Matrix([[a_, b_], [-sp.conjugate(b_), sp.conjugate(a_)]]).det()
check("quaternionic coordinates: det x = |x^{+.+}|^2 + |x^{+.-}|^2", sp.simplify(qd - (a_ * sp.conjugate(a_) + b_ * sp.conjugate(b_))) == 0)
# x^{-.+} = -conj(x^{+.-}), x^{-.-} = conj(x^{+.+}):  d x^{-.+} ^ d x^{-.-} = (-1)(-1) d xbar^{+.+} ^ d xbar^{+.-}
omega_llc = 2 * sigma(2) * (-1) * parity([1, 0])          # Omega ^ d^2x^- in units of d^4x_c
check("Omega ^ d^2x^- = %s d^4x_c ; b-00919: = -8 d^4x_E  =>  d^4x_E = -d^4x_c" % omega_llc, omega_llc == 8)
w_llc = 2 * (-1)                                           # Omega/d^2z = 2, orientation -1
FL = w_llc ** 2 * (sp.Rational(1, 1) / w_llc) ** 3 * NF[2]
print("  LLC H=2: w = -2, triangle (2 vertices, 3 edges): F^LLC/K = %s ; LLC eq-1-7: (-8 pi^2)^-1 I^S1 = K/(8 pi^2) (I^S1 = -K at n=1);"
      " axiom: -c_{2,0} = 1/(8 pi^2)" % sp.simplify(FL))
check("H=2: N_F reproduces c_{2,0} = -1/(8 pi^2) (LLC, vertex volumes in front)", sp.simplify(FL - 1 / (8 * pi ** 2)) == 0)
# S2 (H=3): Omega = i dx^1 dx^2 dx^3, Omega ^ d^3xbar = 8 d^6x_E = i sigma_3 d^6x_c -> d^6x_E = d^6x_c: w = i
w_s2 = I
FS = w_s2 ** 3 * w_s2 ** -4 * NF[3]
print("  S2 H=3: Omega = i d^3z, i*sigma_3 = %s (= 8: d^6x_E is the complex orientation), w = i, box (3 vertices, 4 edges):"
      " F^S2/K = %s" % (sp.simplify(I * sigma(3)), sp.simplify(FS)))
check("H=3: F^S2/K = -1/(8 pi^3), i.e. F^S2 = +I^S2/(8 pi^3) with I^S2 = -K (n=1, CONVENTIONS 3): the vertex-volumes-in-front "
      "value of CONVENTIONS 3 / six-d-Q3 README; interleaved volumes add (-1)^n -> +K/(8 pi^3) = -c_{3,0} K, c_{3,0} = -1/(8 pi^3) "
      "(S2 eq-B-norm)", sp.simplify(I * sigma(3) - 8) == 0 and sp.simplify(FS + 1 / (8 * pi ** 3)) == 0)
check("H=5: N_F = -1/(2 pi i)^5 = type-i ordered heat wheel / K (assemble.py N5)", sp.simplify(NF[5] + 1 / (2 * pi * I) ** 5) == 0)

# ---------------------------------------------------------------- F. physical side
print("F. physical: I_{2H+2} = sum chi ch_{H+1}, ch = tr exp(iF/2pi); P_I(X) := I_{2H+2}|_{F->X} = (i/2pi)^{H+1} I_phys(X)/(H+1)!")
for H in range(1, 6):
    cons = 2 * pi * I * (I / (2 * pi)) ** (H + 1) / factorial(H + 1)          # 2 pi i P_I per unit I_phys
    cov = (I / (2 * pi)) ** H / factorial(H)                                   # Fujikawa: int v [ch]_{2H} per unit tr
    tw = 1 / (factorial(H + 1) * (2 * pi * I) ** H)                            # |N_F c_H H!| / (H+1)! per unit S_H
    print("  H=%d: 2 pi i P_I = %s * I_phys ; covariant (Fujikawa) %s = (H+1) * consistent ; twisted P per unit S_H: %s"
          % (H, sp.simplify(cons), sp.simplify(cov), sp.simplify(tw)))
    check("H=%d |2 pi i P_I| = |twisted P| = 1/((H+1)!(2 pi)^H); phase: 2 pi i P_I = (-1)^{H+1}/((H+1)!(2 pi i)^H); "
          "covariant = -(H+1) 2 pi i P_I" % H,
          sp.simplify(sp.Abs(cons) - sp.Abs(tw)) == 0 and sp.simplify(cons - (-1) ** (H + 1) * tw) == 0
          and sp.simplify(cov + (H + 1) * cons) == 0)
print("  textbook magnitudes (coefficient of tr(v (dA)^H), one Weyl fermion): consistent 1/((H+1)!(2pi)^H), covariant 1/(H!(2pi)^H)")
tb = {1: (1 / (4 * pi), 1 / (2 * pi)), 2: (1 / (24 * pi ** 2), 1 / (8 * pi ** 2))}
for H, (c1, c2) in tb.items():
    check("H=%d consistent = %s, covariant = %s" % (H, c1, c2),
          sp.simplify(c1 - 1 / (factorial(H + 1) * (2 * pi) ** H)) == 0 and sp.simplify(c2 - 1 / (factorial(H) * (2 * pi) ** H)) == 0)

# ---------------------------------------------------------------- G. rows
print("G. rows (S_H from explore/taxonomy/one-loop/REPORT.md section 3; I_phys = -S_H, supertrace.log 38/38)")
ROWS = [("2d (0,2)", 1, "-Tr_adj + Tr_R - Tr_F"), ("2d (4,0)", 1, "-2 Tr_adj + Tr_U"), ("2d (N+,0)", 1, "-(N+/2) Tr_adj"),
        ("4d N=1", 2, "Tr_R - Tr_adj = Tr_R"), ("6d (1,0)", 3, "-Tr_adj + 1/2 Tr_U"), ("8d N=1", 4, "-Tr_adj = 0"),
        ("10d N=1", 5, "-1/2 Tr_adj")]
for name, H, S in ROWS:
    print("  %-10s H=%d  S_H = %-22s twisted P = s_H [S_H]/(%d! (2 pi i)^%d) ; -2 pi i I_{2H+2} = (-1)^{H+1} [S_H]/(%d! (2 pi i)^%d)"
          % (name, H, S, H + 1, H, H + 1, H))
print("  (-1)^{H+1} = +1 at H = 1, 3, 5; -1 at H = 2, 4 = parity of Tr_{V^dual} x^{H+1} = (-1)^{H+1} Tr_V x^{H+1}")

print("all checks: %s (%d)   wall %.1f s" % (all(OK), len(OK), time.time() - T0))
