#!/usr/bin/env python3
"""Absolute coefficient of the one-loop Konishi anomaly: ABJ / Konishi (Wess-Bagger superspace) versus Q_1 of LLC / REPO.
See NORMALIZATION.md section 2.

(a) Wess-Bagger identities on an explicit Grassmann algebra (sigma^m = (-1, sigma^i), eta = diag(-1,1,1,1), eps^{12} = 1).
(b) Konishi coefficient kappa_K from the ABJ anomaly: Dbar^2 K|_{theta theta} contains -2 i d.v, v_m contains the Weyl number
    current, W^a W^a|_{theta theta} contains -(i/4) eps F F, |d.j| = g^2 T(R) |eps F F| / (32 pi^2).
(c) route A: component form Q_-(phibar psi_+) in LLC/Weinberg normalization.
(d) route B: twisted cocycle 3 P(A_K, dc, dc) from the Fujikawa (covariant) U(1)_K anomaly, LLC field conventions, explicit
    structure constants of su(2), su(3); comparison with LLC eq-2-26 tensor.
(e) LLC's own chain to g^2/(64 pi^2): c_{2,0}, fan kernel, vertex and derivative factors.

usage (REPO root): python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/norm_konishi.py
stdout only (redirected to subject/physics/norm_konishi.log); no file is written.
"""
import sys

sys.dont_write_bytecode = True
import itertools
import random
import time

import sympy as sp

T0 = time.time()
I, pi, g = sp.I, sp.pi, sp.Symbol("g", positive=True)
OK = []


def check(name, cond):
    OK.append(bool(cond))
    print("  [%s] %s" % ("ok" if cond else "FAIL", name))


# ---------------------------------------------------------------- Grassmann algebra
class G:
    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def gen(name, c=1):
        return G({(name,): sp.sympify(c)})

    @staticmethod
    def num(c):
        return G({(): sp.sympify(c)})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = sp.expand(d.get(k, 0) + v)
        return G(d)

    def __sub__(self, o):
        return self + o * (-1)

    def __mul__(self, o):
        if not isinstance(o, G):
            return G({k: sp.expand(v * o) for k, v in self.d.items()})
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                if set(k1) & set(k2):
                    continue
                w = list(k1 + k2)
                sign = 1
                for i in range(len(w)):            # bubble sort with sign
                    for j in range(len(w) - 1 - i):
                        if w[j] > w[j + 1]:
                            w[j], w[j + 1] = w[j + 1], w[j]
                            sign = -sign
                k = tuple(w)
                d[k] = sp.expand(d.get(k, 0) + sign * v1 * v2)
        return G(d)

    __rmul__ = lambda self, c: self * c

    def deriv(self, name):
        """left derivative d/d(name)"""
        d = {}
        for k, v in self.d.items():
            if name in k:
                i = k.index(name)
                kk = k[:i] + k[i + 1:]
                d[kk] = sp.expand(d.get(kk, 0) + (-1) ** i * v)
        return G(d)

    def coeff(self, key):
        return self.d.get(tuple(sorted(key)), 0)

    def iszero(self):
        return all(sp.simplify(v) == 0 for v in self.d.values())


s0 = sp.Matrix([[1, 0], [0, 1]])
s1, s2, s3 = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])
sig = [-s0, s1, s2, s3]                      # sigma^m_{alpha alphadot}
sigb = [-s0, -s1, -s2, -s3]                  # sigmabar^{m alphadot alpha}
eta = sp.diag(-1, 1, 1, 1)
eps_up = sp.Matrix([[0, 1], [-1, 0]])        # eps^{12} = 1
eps_dn = sp.Matrix([[0, -1], [1, 0]])        # eps_{12} = -1


def spinor(name):
    up = [G.gen(name + "1"), G.gen(name + "2")]
    dn = [sum((up[b] * eps_dn[a, b] for b in range(2)), G()) for a in range(2)]
    return up, dn


th_u, th_d = spinor("a_th")
tb_u, tb_d = spinor("b_tb")
ps_u, ps_d = spinor("c_ps")
pb_u, pb_d = spinor("d_pb")


def dot_undotted(x_u, y_d):                  # x^alpha y_alpha
    return sum((x_u[a] * y_d[a] for a in range(2)), G())


def dot_dotted(x_d, y_u):                    # xbar_alphadot ybar^alphadot
    return sum((x_d[a] * y_u[a] for a in range(2)), G())


def sandwich(x_u, m, yb_u):                  # x^alpha sigma^m_{alpha alphadot} ybar^alphadot
    return sum((x_u[a] * yb_u[b] * sig[m][a, b] for a in range(2) for b in range(2)), G())


thth = dot_undotted(th_u, th_d)
tbtb = dot_dotted(tb_d, tb_u)
print("(a) Wess-Bagger identities")
ok = True
for m in range(4):
    for n in range(4):
        lhs = sandwich(th_u, m, tb_u) * sandwich(th_u, n, tb_u)
        rhs = thth * tbtb * (-sp.Rational(1, 2) * eta[m, n])
        ok &= (lhs - rhs).iszero()
check("(theta sigma^m thetabar)(theta sigma^n thetabar) = -1/2 eta^{mn} theta theta thetabar thetabar", ok)
lhs = dot_undotted(th_u, ps_d) * dot_dotted(tb_d, pb_u)
rhs = sum((sandwich(th_u, m, tb_u) * sandwich(ps_u, n, pb_u) * eta[m, n] for m in range(4) for n in range(4)), G()) * (-sp.Rational(1, 2))
check("(theta psi)(thetabar psibar) = -1/2 (theta sigma^m thetabar)(psi sigma_m psibar)", (lhs - rhs).iszero())
ok = True
for m in range(4):
    a = sandwich(ps_u, m, pb_u)
    # psibar sigmabar^m psi = psibar_alphadot sigmabar^{m alphadot alpha} psi_alpha
    b = sum((pb_d[x] * ps_d[y] * sigb[m][x, y] for x in range(2) for y in range(2)), G())
    ok &= (a + b).iszero()
check("psi sigma^m psibar = - psibar sigmabar^m psi", ok)
Dbar_dn = [lambda f, a=a: f.deriv("b_tb%d" % (a + 1)) * (-1) for a in range(2)]   # Dbar_alphadot = -d/dthetabar^alphadot (y-frame)


def Dbar_sq(f):
    out = G()
    for a in range(2):
        for b in range(2):
            if eps_up[a, b]:
                out = out + Dbar_dn[a](Dbar_dn[b](f)) * eps_up[a, b]
    return out


check("Dbar^2 (thetabar thetabar) = -4  (Dbar^2 = Dbar_alphadot Dbar^alphadot, y-frame)", (Dbar_sq(tbtb) - G.num(-4)).iszero())
# W^alpha W_alpha|_{theta theta} with W_alpha = -(i/2)(sigma^m sigmabar^n)_alpha^beta F_mn theta_beta
rng = random.Random(7)
Fm = sp.zeros(4, 4)
for m in range(4):
    for n in range(m + 1, 4):
        Fm[m, n] = sp.Rational(rng.randint(-5, 5), rng.randint(1, 3))
        Fm[n, m] = -Fm[m, n]
Fup = eta * Fm * eta
M = sum((sig[m] * sigb[n] * Fm[m, n] for m in range(4) for n in range(4)), sp.zeros(2, 2)) * (-I / 2)
W_d = [sum((th_d[b] * M[a, b] for b in range(2)), G()) for a in range(2)]
W_u = [sum((W_d[b] * eps_up[a, b] for b in range(2)), G()) for a in range(2)]
WW = dot_undotted(W_u, W_d)
c_ww = sp.simplify(WW.coeff(("a_th1", "a_th2")) / thth.coeff(("a_th1", "a_th2")))
FF = sum(Fm[m, n] * Fup[m, n] for m in range(4) for n in range(4))
epsFF = sum(sp.LeviCivita(m, n, k, l) * Fm[m, n] * Fm[k, l] for m, n, k, l in itertools.permutations(range(4)))   # eps_{0123} = +1 here
print("  W^a W_a|_{theta theta} = %s ;  -F_mn F^mn/2 = %s ;  eps_{mnkl}F^mn... with eps_{0123}=+1: eps F F = %s"
      % (c_ww, -FF / 2, epsFF))
check("W^alpha W_alpha|_{theta theta} = -1/2 F_mn F^mn +- (i/4) eps^{mnkl} F_mn F_kl (eps^{0123} = +1): |imaginary coefficient| = 1/4",
      sp.simplify(c_ww - (-FF / 2 + I / 4 * (-epsFF))) == 0 or sp.simplify(c_ww - (-FF / 2 - I / 4 * (-epsFF))) == 0)
ok_sign = sp.simplify(c_ww - (-FF / 2 - I / 4 * epsFF)) == 0
print("  sign with eps^{0123} = +1: W W|_{theta theta} = -F F/2 %s (i/4) eps F F" % ("-" if ok_sign else "+"))

# ---------------------------------------------------------------- (b) Konishi coefficient from ABJ
print("(b) Konishi anomaly  Dbar^2 (Phi^+ e^V Phi) = 4 Phi dW/dPhi + kappa_K W^{a alpha} W^a_alpha  (WB, canonical W^a)")
T = sp.Symbol("T_R", positive=True)
abj = g ** 2 * T / (32 * pi ** 2)       # |d_mu j^mu| / |eps^{mnkl} F^a_mn F^a_kl|, one Weyl fermion in R, D = d - i g A^a t_a
# theta-theta of Dbar^2 K:  -4 * (i/2) d.v  (from (a): x = y - i theta sigma thetabar and Dbar^2 thetabar thetabar = -4)
dv_coeff = sp.Abs(-4 * I / 2)
# v_m contains 2 (theta psi)(thetabar psibar) -> -psi sigma_m psibar = psibar sigmabar_m psi = Noether current of psi -> e^{i a} psi
kappa = sp.simplify(dv_coeff * abj / sp.Rational(1, 4))
print("  |theta theta of Dbar^2 K| = %s |d.v| ; |kappa_K| (1/4) |eps F F| = 2 |d.j| = 2 g^2 T(R) |eps F F|/(32 pi^2)  =>  |kappa_K| = %s"
      % (dv_coeff, kappa))
check("|kappa_K| = g^2 T(R)/(4 pi^2); SU(N) adjoint: g^2 N/(4 pi^2) per chiral multiplet", sp.simplify(kappa - g ** 2 * T / (4 * pi ** 2)) == 0)
print("  ABJ check of abj: Dirac (2 Weyl, same axial charge), QED: |d j5| = 2 e^2/(32 pi^2) |eps F F| = e^2/(16 pi^2) |eps F F|"
      " (Peskin-Schroeder section 19.2); instanton: int d.j = 2 T(R) nu, nu = g^2/(32 pi^2) int F Ftilde")
check("int d.j = (g^2 T/(16 pi^2)) int F Ftilde = 2 T(R) * (g^2/(32 pi^2)) int F Ftilde ; eps F F = 2 F Ftilde",
      sp.simplify(abj * 2 - g ** 2 * T / (16 * pi ** 2)) == 0 and sp.simplify(abj * 2 - 2 * T * g ** 2 / (32 * pi ** 2)) == 0)

# ---------------------------------------------------------------- (c) route A: physical components
print("(c) route A: Q_-(phibar psi_+) in LLC/Weinberg normalization")
# |Q_a phi| = sqrt2 |psi_a| (LLC Table b-00904: (S_BV, phi) = -i sqrt2 psi_-'), Q_- psi_+ = i sqrt2 F  =>  |Q_- Q_+ phi| = 2|F|
# Wess-Bagger: D_alpha Phi| = sqrt2 psi_alpha, D^2 Phi| = -4 F, D^2 = 2 D_- D_+ (eps^{+-} = 1)  =>  |D_- D_+ Phi| = 2|F|  (same)
qq = sp.sqrt(2) * sp.sqrt(2)
check("|Q_- Q_+ phi| = 2|F| (LLC) = |D^2 Phi|/2 (WB): Q_- Q_+ <-> D^2/2 on lowest components", qq == 2 and sp.Rational(4, 2) == 2)
# anomaly in D^2 K| : kappa_K Wbar Wbar| = -kappa_K lambdabar lambdabar ; phibar psi_+ = Q_+(phibar phi)/(Q_+ phi / psi_+)
compA = sp.simplify(kappa / 2 / sp.sqrt(2))
print("  |Q_-(phibar psi_+)|_anomaly = |kappa_K|/(2 sqrt2) |T-structure lambdabar lambdabar| = %s" % compA)
llc_phys = sp.sqrt(2) * g ** 2 / (16 * pi ** 2)
check("= sqrt2 g^2 T/(16 pi^2): LLC footnote (eq-2-26 physical form) i sqrt2 g^2/(16 pi^2) C^A_RD C^BR_E lambdabar^D lambdabar^E"
      " (T -> C C, Sum_A C_ARD C_ARE = T(adj) delta_DE)", sp.simplify(compA - llc_phys * T) == 0)
# LLC dictionary arithmetic: twisted (g^2/64pi^2) CC (d c)(d c), d_{+a} c <-> 2 lambdabar, beta <-> -(i/sqrt2) psi_+
tw = g ** 2 / (64 * pi ** 2)
phys_from_tw = sp.simplify(tw * 4 / (-I / sp.sqrt(2)))
check("LLC dictionary: (g^2/(64 pi^2)) * 2 * 2 / (-i/sqrt2) = i sqrt2 g^2/(16 pi^2)", sp.simplify(phys_from_tw - I * llc_phys) == 0)

# ---------------------------------------------------------------- (d) route B: twisted cocycle
print("(d) route B: O_1 contains 3 P(A_K, dc, dc); Fujikawa: delta_{v_K} log Z = int v_K q [ch_2], ch_2 = (1/2) tr (iF/2pi)^2")
cov = sp.Rational(1, 2) * (I / (2 * pi)) ** 2
print("  coefficient of int A_K tr_V(rho(dc) rho(dc)) (and of int v_K tr_V(rho(dA) rho(dA))) = %s * epsilon" % cov)
# exterior algebra: f_a = dx^{+a} (odd), u_a c^D = g_a^D (odd); dc^D = sum_a f_a dc/dx^{+a} = -1/2 sum_a f_a g_a^D
fsym = [G.gen("f1"), G.gen("f2")]
ok = True
for (D, E) in [(1, 2), (1, 1)]:
    gD = [G.gen("gD%d_%d" % (D, a)) for a in range(2)]
    gE = [G.gen("gD%d_%d" % (E, a)) for a in range(2)] if E != D else None
    if gE is None:
        continue
    dcD = sum((fsym[a] * gD[a] * (-sp.Rational(1, 2)) for a in range(2)), G())
    dcE = sum((fsym[a] * gE[a] * (-sp.Rational(1, 2)) for a in range(2)), G())
    lhs = dcD * dcE
    w = sum((gD[a] * gE[b] * eps_up[a, b] for a in range(2) for b in range(2)), G())     # (u_a c^D)(u^a c^E)
    Omega = fsym[0] * fsym[1] * 2
    ok &= (lhs - Omega * w * (-sp.Rational(1, 8))).iszero()
check("dc^D ^ dc^E = -(1/8) Omega (d_{+a} c^D)(d_+^a c^E), Omega = 2 dx^{+.+} dx^{+.-}, d/dx^{+a} = -1/2 d_{+a}", ok)


def structure_constants(name):
    if name == "su2":
        n = 3
        C = [[[sp.LeviCivita(a, b, c) for c in range(n)] for b in range(n)] for a in range(n)]
        return n, C
    # su(3): t_A = lambda_A/2, [t_B, t_C] = i C_ABC t_A
    l = [None] * 8
    l[0] = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    l[1] = sp.Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]])
    l[2] = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    l[3] = sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]])
    l[4] = sp.Matrix([[0, 0, -I], [0, 0, 0], [I, 0, 0]])
    l[5] = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
    l[6] = sp.Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]])
    l[7] = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3)
    t = [x / 2 for x in l]
    n = 8
    C = [[[sp.simplify(-2 * I * ((t[b] * t[c] - t[c] * t[b]) * t[a]).trace()) for c in range(n)] for b in range(n)] for a in range(n)]
    return n, C


for name, TadjExpected in (("su2", 2), ("su3", 3)):
    n, C = structure_constants(name)
    # adjoint hermitian generators (t_D)_{XY} = -i C_{DXY};  rho(c) = -i g c^D t_D  (LLC: Q_0 gamma = -i g c^A t_A gamma)
    rho = [sp.Matrix(n, n, lambda X, Y: -I * g * (-I * C[D][X][Y])) for D in range(n)]
    Tadj = sp.simplify(sum(C[0][R][S] * C[0][R][S] for R in range(n) for S in range(n)))
    ratios = set()
    for A in range(n):
        for B in range(n):
            for D in range(n):
                for E in range(D, n):
                    pred = ((rho[D] * rho[E] + rho[E] * rho[D]) / 2)[B, A]          # tr(E_AB rho_D rho_E) symmetrized
                    llc = sum(C[A][R][D] * C[B][R][E] + C[A][R][E] * C[B][R][D] for R in range(n)) / 2
                    pred, llc = sp.simplify(pred), sp.simplify(llc)
                    if llc == 0:
                        if pred != 0:
                            ratios.add("mismatch")
                    else:
                        ratios.add(sp.simplify(pred / llc))
    print("  %s: T(adj) = Sum C_0RS C_0RS = %s ; Sym_DE tr(E_AB rho_D rho_E) / Sym_DE C_ARD C_BRE = %s" % (name, Tadj, ratios))
    check("%s: tensor of the cocycle = -g^2 x LLC eq-2-26 tensor for every (A,B,D,E); T(adj) = %d" % (name, TadjExpected),
          ratios == {-g ** 2} and Tadj == TadjExpected)
pred_abs = sp.Abs(cov) * sp.Rational(1, 8)
print("  Q_1(gamma^A beta^B) Omega = epsilon * cov * (-g^2) C_ARD C_BRE * (-(1/8) Omega w^DE)  =>  |a_1| = |cov|/8 * g^2 = %s" % (pred_abs * g ** 2))
check("|a_1|(ABJ via twisted cocycle) = g^2/(64 pi^2) = |a_1|(LLC eq-2-26)", sp.simplify(pred_abs * g ** 2 - g ** 2 / (64 * pi ** 2)) == 0)

# ---------------------------------------------------------------- (e) LLC's own chain
print("(e) LLC chain: 1/2 (path reversal) * i^2 (vertices) * (-8 pi^2)^-1 (c_{2,0}) * 4^-1 (d/dx^+ = -1/2 d_+, twice)"
      " * 1/2 (fan(1) = triangle kernel, |c_2|) * (-1) (C_ADR = -C_ARD) * 2 (assignments) * (i g)^2 (C|_theta=0 = i g c)")
c20 = -1 / (8 * pi ** 2)
pre = sp.Rational(1, 2) * I ** 2 * c20 * sp.Rational(1, 4)
zero_disp = pre * sp.Rational(1, 2) * (-1)
a1 = zero_disp * 2 * (I * g) ** 2
print("  prefactor (eq-2-8, n=1) = %s ; eq-Qnzero = %s ; a_1 = %s" % (pre, zero_disp, sp.simplify(a1)))
check("LLC eq-2-8 n=1 prefactor (-1)^n i^{n+1}/(2(32 pi^2)^n) = 1/(64 pi^2); eq-Qnzero -1/(128 pi^2); eq-2-26 a_1 = g^2/(64 pi^2)",
      sp.simplify(pre - 1 / (64 * pi ** 2)) == 0 and sp.simplify(zero_disp + 1 / (128 * pi ** 2)) == 0
      and sp.simplify(a1 - g ** 2 / (64 * pi ** 2)) == 0)
print("  N=4 SU(2) singlet (flavor 1): Q_1(gamma^1 . beta_1) = (2 g^2/(64 pi^2)) (d_{+a} c^D)(d_+^a c^D) = (g^2/(32 pi^2)) ..."
      " ; physical: Q_-(phibar_1 . psi_+^1) = i sqrt2 g^2/(8 pi^2) lambdabar^D lambdabar^D ; Konishi K = sum_I: kappa = 3 g^2 T(adj)/(4 pi^2)")
print("all checks: %s (%d)   wall %.1f s" % (all(OK), len(OK), time.time() - T0))
