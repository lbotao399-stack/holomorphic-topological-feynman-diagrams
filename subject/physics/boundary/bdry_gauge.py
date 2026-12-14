#!/usr/bin/env python3
r"""Wick weights of the half-space bubble: chiral (rep V) and gauge multiplet (adjoint, background field) at (H,T) = (1,1).
Record: subject/physics/boundary/BOUNDARY_THEORIES.md section 2.

Letters and interaction (explore/physics/3dN2-supercharge/REPORT.md section 0):
  chiral   I = psi_i c^a rho_a^i_j phi^j          psi odd, c odd, phi even,  eta(phi, psi) = 1
  gauge    I = 1/2 f_bc^a B_a c^b c^c ;  c = c_bg + c_q  =>  f_bc^a B_a c_bg^b c_q^c      B even, c odd, eta(c, B) = 1
  2d (1,0) beta gamma:  I = beta_i c^a rho_a^i_j gamma^j   beta even, gamma even
Rule (same report, section 2.1): contracted pairs (x_e, y_e), x_e at e(0), moved to the front in edge order; Koszul sign;
pair -> eta(x_e, y_e); survivors in original order.  Bubble: edge a = (x@V0, y@V1), edge b = (x@V1, y@V0).
Boundary conditions (CDG HTML v1 section 3.6):  D: Phi| = 0,  N: Psi| = 0,  script-D: A| = 0,  script-N: B| = 0;
x-end = e(0) vanishes  <=>  eta = +1;  y-end = e(1) vanishes  <=>  eta = -1.
Boundary anomaly (bdry_bubble.py):  Theta = -(eta/2) * W * K_2d,  with W the Wick weight; beta gamma unit: W_bg = +tr_V.

usage (REPO root): python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary/bdry_gauge.py
"""
import sys

sys.dont_write_bytecode = True
import time
from fractions import Fraction as Fr
from itertools import product

import sympy as sp

T0 = time.time()
NP, NF = 0, 0


def check(name, ok, detail=""):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""))


def koszul(letters, target):
    """letters: list of (name, parity); target: permutation (list of names).  Sign of reordering the odd letters."""
    odd = [n for n, p in letters if p]
    pos = {n: k for k, n in enumerate(odd)}
    seq = [pos[n] for n in target if n in pos]
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def bubble_sign(vertex, xname, yname, par):
    """vertex: ordered letter names at a vertex (V0 copy with suffix 0, V1 with suffix 1).
    pairs: a = (x0, y1), b = (x1, y0).  Returns Koszul sign and survivors order."""
    letters = [(n + "0", par[n]) for n in vertex] + [(n + "1", par[n]) for n in vertex]
    pairs = [xname + "0", yname + "1", xname + "1", yname + "0"]
    surv = [n for n, _ in letters if n not in pairs]
    return koszul(letters, pairs + surv), surv


# ------------------------------------------------------------------ Lie algebra data
def su_n(n):
    """basis T_a (hermitian, tr T_a T_b = delta_ab / 2) as sympy matrices;  t_a = -i T_a,  [t_a, t_b] = f_ab^c t_c."""
    Ts = []
    for i in range(n):
        for j in range(i + 1, n):
            E = sp.zeros(n)
            E[i, j] = E[j, i] = sp.Rational(1, 2)
            Ts.append(E)
            E = sp.zeros(n)
            E[i, j] = -sp.I / 2
            E[j, i] = sp.I / 2
            Ts.append(E)
    for k in range(1, n):
        E = sp.zeros(n)
        for i in range(k):
            E[i, i] = 1
        E[k, k] = -k
        Ts.append(E / sp.sqrt(2 * k * (k + 1)))
    ts = [-sp.I * T for T in Ts]
    d = len(ts)
    f = [[[sp.nsimplify(sp.simplify(-2 * (((ts[a] * ts[b] - ts[b] * ts[a]) * Ts[c]).trace()) / sp.I))
           for c in range(d)] for b in range(d)] for a in range(d)]
    # check [t_a,t_b] = f_ab^c t_c
    for a in range(d):
        for b in range(d):
            lhs = ts[a] * ts[b] - ts[b] * ts[a]
            rhs = sum((f[a][b][c] * ts[c] for c in range(d)), sp.zeros(n))
            assert sp.simplify(lhs - rhs) == sp.zeros(n)
    return ts, f


def wick_chiral(rho, a0, a1, vertex_order=("psi", "c", "phi"), par=None):
    par = par or {"psi": 1, "c": 1, "phi": 0}
    s, surv = bubble_sign(list(vertex_order), "phi", "psi", par)
    # tensor: rho_{a0}^i_j (V0: psi_i, phi^j), rho_{a1}^k_l (V1);  a: phi^j@V0 - psi_k@V1 -> delta_jk ; b: phi^l@V1 - psi_i@V0 -> delta_li
    return s * (rho[a0] * rho[a1]).trace(), surv


def wick_gauge(f, b0, b1):
    par = {"B": 0, "cb": 1, "cq": 1}
    s, surv = bubble_sign(["B", "cb", "cq"], "cq", "B", par)
    d = len(f)
    # V0: f_{b0 c}^a B_a cb^{b0} cq^c ;  V1: f_{b1 c'}^{a'} B_a' cb^{b1} cq^c' ;  a: cq^c@V0 - B_a'@V1 -> c = a' ; b: cq^c'@V1 - B_a@V0 -> c' = a
    tot = sum(f[b0][c][a] * f[b1][a][c] for a in range(d) for c in range(d))
    return s * tot, surv


print("bdry_gauge.py")
print("=" * 100)
print("[A] Koszul signs of the bubble")
s3, surv3 = bubble_sign(["psi", "c", "phi"], "phi", "psi", {"psi": 1, "c": 1, "phi": 0})
s2, surv2 = bubble_sign(["beta", "c", "gamma"], "gamma", "beta", {"beta": 0, "c": 1, "gamma": 0})
sg, survg = bubble_sign(["B", "cb", "cq"], "cq", "B", {"B": 0, "cb": 1, "cq": 1})
print("    3d chiral (psi c phi): sign %+d, survivors %s" % (s3, surv3))
print("    2d beta gamma (beta c gamma): sign %+d, survivors %s" % (s2, surv2))
print("    3d gauge (B c_bg c_q): sign %+d, survivors %s" % (sg, survg))
check("A1 w_1 = W_3d(chiral)/W_2d(beta gamma) = +1 (same survivors c0 c1)", s3 == s2 == 1 and surv3 == surv2 == ["c0", "c1"])
check("A2 gauge loop Koszul sign = -1 (odd c_q in the loop: supertrace)", sg == -1 and survg == ["cb0", "cb1"])
# invariance of the sign under the letter order inside the vertex (all orders with the same survivors' relative order)
from itertools import permutations
ok = True
for perm in permutations(["psi", "c", "phi"]):
    s_, sv = bubble_sign(list(perm), "phi", "psi", {"psi": 1, "c": 1, "phi": 0})
    ok = ok and s_ == 1
check("A3 chiral sign = +1 for every letter order in the vertex", ok)
ok = True
for perm in permutations(["B", "cb", "cq"]):
    s_, sv = bubble_sign(list(perm), "cq", "B", {"B": 0, "cb": 1, "cq": 1})
    ok = ok and s_ == -1
check("A4 gauge sign = -1 for every letter order in the vertex", ok)

print("-" * 100)
print("[B] trace normalization: Tr := (1/2h) tr_adj (DGP sec. 2.4.1), T_R: tr_R(t_a t_b) = T_R Tr(t_a t_b)")
results = {}
for n in (2, 3):
    ts, f = su_n(n)
    d = len(ts)
    ad = [sp.Matrix(d, d, lambda c, b: f[a][b][c]) for a in range(d)]  # (ad_a)^c_b = f_ab^c
    h = n
    for a0, a1 in [(0, 0), (0, 1), (d - 1, d - 1)]:
        trf = sp.simplify((ts[a0] * ts[a1]).trace())
        tra = sp.simplify((ad[a0] * ad[a1]).trace())
        Tr = tra / (2 * h)
        Wc, _ = wick_chiral(ts, a0, a1)
        Wg, _ = wick_gauge(f, a0, a1)
        if Tr != 0:
            results[(n, a0, a1)] = (sp.simplify(trf / Tr), sp.simplify(Wg / Tr), sp.simplify(Wc / Tr))
        else:
            results[(n, a0, a1)] = (trf, Wg, Wc)
    vals = [v for k, v in results.items() if k[0] == n and k[1] == k[2]]
    okT = all(v[0] == 1 for v in vals)
    okG = all(sp.simplify(v[1] + 2 * h) == 0 for v in vals)
    offd = results[(n, 0, 1)]
    check("B1 su(%d): T_fund = 1, gauge Wick weight W_g = -tr_adj = -2h Tr = -%d Tr; off-diagonal 0" % (n, 2 * h), okT and okG and all(x == 0 for x in offd),
          "diag (T_fund, W_g/Tr, W_c/Tr) = %s" % vals)
# u(1) charges q: W_c = q^2 (rho = -i q)
for q in (1, 2, -3):
    Wc, _ = wick_chiral([sp.Matrix([[-sp.I * q]])], 0, 0)
    check("B2 u(1) charge %d: W_c = tr(rho rho) = -q^2 (rho = -i q; Tr f^2 normalization: t = -i) ;  |W_c| = q^2" % q, Wc == -q * q)

print("-" * 100)
print("[C] boundary anomaly coefficients, units: 2d beta gamma in V (W_bg = tr_V) and DGP f^2 (left Weyl +1, (0,2) chiral -1)")
print("    Theta = -(eta/2) W K_2d;  beta-gamma unit Theta_bg = W_bg K_2d with W_bg = tr_V(rho rho)")
rows = []
for name, eta, W in [("chiral N (Psi|=0)", -1, "tr_V"), ("chiral D (Phi|=0)", +1, "tr_V"),
                     ("gauge script-N (B|=0)", -1, "-tr_adj"), ("gauge script-D (A|=0)", +1, "-tr_adj")]:
    coef = Fr(-eta, 2) * (1 if W == "tr_V" else -1)
    rows.append((name, eta, W, coef))
    print("    %-24s eta=%+d  W=%-8s  Theta = %+s x [tr_R-weighted beta gamma unit]" % (name, eta, W, coef))
# DGP units: beta gamma (0,2) chiral = -T_R Tr f^2 ; adjoint: T_adj = 2h
dgp = {}
for name, eta, W, coef in rows:
    if W == "tr_V":
        dgp[name] = ("%s T_R Tr f^2" % (-coef))
    else:
        dgp[name] = ("%s h Tr f^2" % (-coef * 2))
for k, v in dgp.items():
    print("    DGP units: %-24s %s" % (k, v))
check("C1 chiral N: -1/2 T_R Tr f^2  (DGP eq. (51), N)", dgp["chiral N (Psi|=0)"] == "-1/2 T_R Tr f^2")
check("C2 chiral D: +1/2 T_R Tr f^2  (DGP eq. (51), D)", dgp["chiral D (Phi|=0)"] == "1/2 T_R Tr f^2")
check("C3 gauge script-N: +h Tr f^2  (DGP eq. (72))", dgp["gauge script-N (B|=0)"] == "1 h Tr f^2")
check("C4 gauge script-D: -h Tr f^2  (DGP eq. (75))", dgp["gauge script-D (A|=0)"] == "-1 h Tr f^2")

print("-" * 100)
print("[D] totals with the bulk CS inflow +k Tr f^2 [lit DGP sec. 2.4, bulk on x_perp <= 0]")


def total(k, h, chirals, gauge_bc):
    tot = Fr(k) + (Fr(h) if gauge_bc == "N" else -Fr(h))
    for T, bc in chirals:
        tot += (Fr(-1, 2) if bc == "N" else Fr(1, 2)) * T
    return tot


kk = sp.Symbol("k")
check("D1 U(1)_{1/2} + Phi(q=1), (script-N, N): k + 0 - 1/2 = 0", total(Fr(1, 2), 0, [(1, "N")], "N") == 0)
check("D2 U(1)_{-1/2} + Phi(q=1), (script-N, D): k + 0 + 1/2 = 0", total(Fr(-1, 2), 0, [(1, "D")], "N") == 0)
for n in (2, 3, 4):
    print("    SU(%d)_k: script-D  ->  boundary G-symmetry anomaly (k - %d) Tr f^2 ;  script-N + N_f fund (N)  ->  k + %d - N_f/2 = 0 required" % (n, n, n))
print("    [lit] CDG HTML v1 eq. (11): Dirichlet boundary algebra KM[G_{k-h}];  script-D column above: k - h  (agrees)")
print("=" * 100)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NP, NF, time.time() - T0))
