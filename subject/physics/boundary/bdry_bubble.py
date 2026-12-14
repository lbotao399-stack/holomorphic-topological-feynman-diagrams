#!/usr/bin/env python3
r"""Boundary one-loop anomaly of the (H,1) half-space polygon; 3d N=2 chiral with N / D boundary condition.
Record: subject/physics/boundary/BOUNDARY_THEORIES.md section 1.

Conventions (BOUNDARY.md section 0): edges e = (e0 -> e1); boundary direction u in [0, inf);
p_e = P(u_e0 - u_e1) + eta_e P(u_e0 + u_e1),  P_t(x) = t^{-1/2} e^{-x^2/t} (dx - c (x/t) dt);  measure pi^{-1/2} du;
hol: p_e = t^{-1} e^{-|z_e|^2/t} (dzbar_e - (zbar_e/t) dt),  measure pi^{-1} d^2z,  root z_0 = 0.
3d N=2 chiral: e0 = Phi end, e1 = Psi end;  N (Psi| = 0)  <=>  eta = -1;  D (Phi| = 0)  <=>  eta = +1.

route F  : thm:bdry (repo implementation subject/foundations/boundary/check_boundary.formula_total, exact rationals);
route C  : closed form of this file (pattern sum, m_d = 0);
route Q  : literal image forms, literal exterior algebra, scipy quadrature over [0,inf)^m and C (no patterns, no unfolding).

usage (REPO root):  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary/bdry_bubble.py
stdout only.
"""
import sys

sys.dont_write_bytecode = True
import math
import time
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp
from scipy import integrate

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "subject" / "foundations" / "boundary"))
sys.path.insert(0, str(ROOT / "subject" / "foundations" / "defects"))
sys.path.insert(0, str(ROOT / "code"))
from check_boundary import formula_total  # noqa: E402
from posspace import QI  # noqa: E402
import htk  # noqa: E402
from htk.graph import polygon  # noqa: E402

T0 = time.time()
NPASS, NFAIL = 0, 0


def check(name, ok, detail=""):
    global NPASS, NFAIL
    if ok:
        NPASS += 1
    else:
        NFAIL += 1
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""))


def qf(x):
    x = QI.of(x)
    return complex(float(x.re), float(x.im))


# ------------------------------------------------------------------ route C: closed form of the boundary factor
def signed_B(m, edges, s):
    return [[(1 if v == a else 0) - (s[e] if v == b else 0) for v in range(m)] for e, (a, b) in enumerate(edges)]


def det_fr(M):
    M = [row[:] for row in M]
    n, d = len(M), Fr(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            return Fr(0)
        if p != i:
            M[i], M[p] = M[p], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n):
                M[r][c] -= f * M[i][c]
    return d


def inv_fr(M):
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for i in range(n):
        p = next(r for r in range(i, n) if A[r][i] != 0)
        A[i], A[p] = A[p], A[i]
        pv = A[i][i]
        A[i] = [x / pv for x in A[i]]
        for r in range(n):
            if r != i and A[r][i] != 0:
                f = A[r][i]
                A[r] = [x - f * y for x, y in zip(A[r], A[i])]
    return [row[n:] for row in A]


def boundary_factor_closed(m, edges, t, eta, kappa):
    """m_d = 0 (V_f = empty, N = |V|): 2^{-m} sum_{sigma in Sigma} w_eta(sigma) sgn(det B^sigma) exp(-kappa^T A^{-1} kappa).
    returns dict exponent -> rational coefficient."""
    out = {}
    for s in product((1, -1), repeat=len(edges)):
        B = signed_B(m, edges, s)
        dB = det_fr([[Fr(x) for x in row] for row in B])
        if dB == 0:
            continue
        A = [[sum(Fr(B[e][v] * B[e][w], 1) / Fr(t[e]) for e in range(len(edges))) for w in range(m)] for v in range(m)]
        Ai = inv_fr(A)
        expo = -sum(Fr(kappa[i]) * Ai[i][j] * Fr(kappa[j]) for i in range(m) for j in range(m))
        w = 1
        for e in range(len(edges)):
            if s[e] < 0:
                w *= eta[e]
        out[expo] = out.get(expo, Fr(0)) + Fr(w * (1 if dB > 0 else -1), 2 ** m)
    return {k: v for k, v in out.items() if v}


def eval_expo_dict(d):
    return sum(float(c) * math.exp(float(k)) for k, c in d.items())


# ------------------------------------------------------------------ route Q: literal boundary factor by quadrature
def Pcoef(t, x):
    return t ** -0.5 * math.exp(-x * x / t)


def topcoef_boundary(m, edges, t, eta, u, images=None):
    """det M,  M_{e v} = coefficient of du_v in the literal p_e (images: list of (shift-sign, offset, weight))."""
    M = np.zeros((m, m))
    for e, (a, b) in enumerate(edges):
        terms = images(e, u) if images else [((1, 0.0), 1.0), ((-1, 0.0), eta[e])]
        for (sg, off), w in terms:
            # x = u_a - sg*u_b - off ; dx = du_a - sg du_b
            x = u[a] - sg * u[b] - off
            c = w * Pcoef(t[e], x)
            M[e][a] += c
            M[e][b] -= sg * c
    return np.linalg.det(M)


def source_proj(kap, chi_v, u):
    # c_v = (e^{2 i k u} - chi e^{-2 i k u})/2 : chi = -1 -> cos, chi = +1 -> i sin
    return math.cos(2 * kap * u) if chi_v == -1 else 1j * math.sin(2 * kap * u)


def quad_boundary(m, edges, t, eta, kappa, plain=False, L=None):
    chis = []
    for v in range(m):
        out = sum(1 for a, b in edges if a == v)
        c = -1 if out % 2 else 1
        for e, (a, b) in enumerate(edges):
            if v in (a, b):
                c *= eta[e]
        chis.append(c)
    cut = L if L is not None else 9.0 * math.sqrt(max(float(x) for x in t)) + 3.0

    def f(*uu):
        u = list(uu)[::-1]  # scipy passes innermost variable first
        val = topcoef_boundary(m, edges, [float(x) for x in t], eta, u)
        src = 1.0
        for v in range(m):
            src *= (np.exp(2j * kappa[v] * u[v]) if plain else source_proj(kappa[v], chis[v], u[v]))
        return val * src * math.pi ** (-m / 2)

    def part(fn):
        if m == 2:
            return integrate.dblquad(lambda y, x: fn(y, x), 0, cut, 0, cut, epsabs=1e-12, epsrel=1e-10)[0]
        if m == 3:
            return integrate.tplquad(lambda z, y, x: fn(z, y, x), 0, cut, 0, cut, 0, cut, epsabs=1e-10, epsrel=1e-8)[0]
        raise ValueError

    re = part(lambda *a: np.real(f(*a)))
    im = part(lambda *a: np.imag(f(*a)))
    return complex(re, im)


def cyc(m):
    return [(k, (k + 1) % m) for k in range(m)]


print("bdry_bubble.py  (REPO %s)" % ROOT.name)
print("=" * 100)
print("[A] boundary factor R(C_m; eta, kappa) = int_{[0,inf)^m} (wedge_e p_e)_{du_0..du_{m-1}} prod_v c_v dmu ; cycle 0->1->..->m-1->0")
tcases = {2: [(Fr(1), Fr(1)), (Fr(2, 3), Fr(5, 2)), (Fr(1, 7), Fr(3))], 3: [(Fr(1), Fr(2), Fr(1, 2)), (Fr(3, 4), Fr(1, 3), Fr(2))],
          4: [(Fr(1), Fr(2), Fr(1, 2), Fr(3))]}
for m, tl in tcases.items():
    E = cyc(m)
    for t in tl:
        for eta in ((1,) * m, (-1,) * m):
            dC = boundary_factor_closed(m, E, t, eta, [0] * m)
            vC = eval_expo_dict(dC)
            d = {"kind": "real", "fixed": {}, "source": {v: 0 for v in range(m)}, "eta": eta}
            tot, _, _ = formula_total(m, E, list(t), [d])
            vF = sum(qf(f.get(0, QI(0))) * float(U[0]) ** -0.5 * math.exp(float(ex.re)) for (U, ex), f in tot.items())
            exact = (sum(dC.values()) == Fr(eta[0], 2))
            check("A1 m=%d t=%s eta=%+d  closed form = eta/2 exactly; route F" % (m, tuple(str(x) for x in t), eta[0]),
                  exact and abs(vF - eta[0] / 2) < 1e-14, "C=%s F=%.15f" % (sum(dC.values()), vF.real))
for m in (2, 3):
    for t in tcases[m][:1 if m == 3 else 2]:
        for eta in ((1,) * m, (-1,) * m):
            vQ = quad_boundary(m, cyc(m), t, eta, [0] * m)
            check("A2 m=%d t=%s eta=%+d  quadrature (route Q) = eta/2" % (m, tuple(str(x) for x in t), eta[0]),
                  abs(vQ - eta[0] / 2) < 2e-7, "Q=%.10f" % vQ.real)
# kappa != 0: projected sources (cos at every cycle vertex, chi = -1)
for (m, t, kap) in [(2, (Fr(2, 3), Fr(5, 2)), [Fr(1, 2), Fr(-1, 3)]), (2, (Fr(1), Fr(1)), [Fr(1), Fr(1, 4)])]:
    for eta in ((1,) * m, (-1,) * m):
        dC = boundary_factor_closed(m, cyc(m), t, eta, kap)
        vC = eval_expo_dict(dC)
        d = {"kind": "real", "fixed": {}, "source": {v: kap[v] for v in range(m)}, "eta": eta}
        tot, _, _ = formula_total(m, cyc(m), list(t), [d])
        vF = sum(qf(f.get(0, QI(0))) * float(U[0]) ** -0.5 * math.exp(float(ex.re)) for (U, ex), f in tot.items())
        vQ = quad_boundary(m, cyc(m), t, eta, [float(x) for x in kap])
        check("A3 m=2 t=%s kappa=%s eta=%+d  C = F = Q" % (tuple(map(str, t)), tuple(map(str, kap)), eta[0]),
              abs(vC - vF) < 1e-13 and abs(vC - vQ) < 2e-7, "C=%.12f F=%.12f Q=%.12f" % (vC, vF.real, vQ.real))
# closed form at m = 2, kappa != 0 (eq:bdrybubble)
ta, tb, k0, k1, eta_s = sp.symbols("t_a t_b kappa_0 kappa_1 eta", positive=True)
bub = eta_s / 4 * (sp.exp(-(ta * (k0 - k1) ** 2 + tb * (k0 + k1) ** 2) / 4) + sp.exp(-(ta * (k0 + k1) ** 2 + tb * (k0 - k1) ** 2) / 4))
dC = boundary_factor_closed(2, cyc(2), (Fr(2, 3), Fr(5, 2)), (1, 1), [Fr(1, 2), Fr(-1, 3)])
vb = float(bub.subs({ta: sp.Rational(2, 3), tb: sp.Rational(5, 2), k0: sp.Rational(1, 2), k1: sp.Rational(-1, 3), eta_s: 1}))
check("A4 m=2 closed form = calc:bdry eq:bdrybubble", abs(eval_expo_dict(dC) - vb) < 1e-15, "%.15f" % vb)
for m in range(2, 8):
    ok = all(sum(boundary_factor_closed(m, cyc(m), [Fr(k + 1, 3) for k in range(m)], (h,) * m, [0] * m).values()) == Fr(h, 2)
             for h in (1, -1))
    check("A5 m=%d  R(C_m; eta, 0) = eta/2 exactly (2^{m-1} unbalanced patterns, det B^s = 2)" % m, ok)

print("-" * 100)
print("[A-] negative controls")
for m in (2, 3):
    t = tcases[m][0]
    v = quad_boundary(m, cyc(m), t, (0,) * m, [0] * m)
    check("N1 m=%d no image term (eta = 0): R = 0" % m, abs(v) < 1e-12, "Q=%.2e" % abs(v))
    mix = (1,) + (-1,) * (m - 1)
    dC = boundary_factor_closed(m, cyc(m), t, mix, [0] * m)
    vQ = quad_boundary(m, cyc(m), t, mix, [0] * m)
    check("N2 m=%d mixed eta %s (no Lagrangian b.c.): R = 0" % (m, mix), sum(dC.values()) == 0 and abs(vQ) < 2e-7,
          "C=%s Q=%.2e" % (sum(dC.values()), abs(vQ)))
# symbolic: no image term -> det M = 0 identically (rows sum to zero)
uu = sp.symbols("u0:4")
tt = sp.symbols("t0:4", positive=True)
for m in (2, 3, 4):
    M = sp.zeros(m, m)
    for e, (a, b) in enumerate(cyc(m)):
        g = sp.exp(-(uu[a] - uu[b]) ** 2 / tt[e]) / sp.sqrt(tt[e])
        M[e, a] += g
        M[e, b] -= g
    check("N3 m=%d without images det M == 0 symbolically" % m, sp.simplify(M.det()) == 0)
t = (Fr(2, 3), Fr(5, 2))
kap = [0.5, -1 / 3]
vP = quad_boundary(2, cyc(2), t, (1, 1), kap, plain=True)
vC = eval_expo_dict(boundary_factor_closed(2, cyc(2), t, (1, 1), [Fr(1, 2), Fr(-1, 3)]))
check("N4 plain sources e^{2 i kappa u} (no parity projection) != closed form", abs(vP - vC) > 1e-3,
      "plain Q=%.6f%+.6fi  closed=%.6f" % (vP.real, vP.imag, vC))
vW = eval_expo_dict(boundary_factor_closed(2, cyc(2), t, (-1, -1), [Fr(1, 2), Fr(-1, 3)]))
check("N5 wrong eta (eta -> -eta) flips the sign", abs(vW + vC) < 1e-15)

print("-" * 100)
print("[B] interval [0,l], image group u -> +-u + 2 n l, weight (eta_0 eta_l)^n, eta_0 at the reflection: R_int = (eta_0 + eta_l)/2")


def interval_images(eta0, etal, l, nmax=12):
    def imgs(e, u):
        out = []
        for n in range(-nmax, nmax + 1):
            w = (eta0 * etal) ** abs(n)
            out.append(((1, 2 * n * l), w))
            out.append(((-1, 2 * n * l), w * eta0))
        return out
    return imgs


def interval_quad(t, eta0, etal, l):
    imgs = interval_images(eta0, etal, l)

    def f(y, x):
        return topcoef_boundary(2, cyc(2), t, None, [x, y], images=imgs) / math.pi
    return integrate.dblquad(f, 0, l, 0, l, epsabs=1e-11, epsrel=1e-9)[0]


def pullback_bc(t, eta0, etal, l, end, slot):
    """coefficient of du_free in p_e restricted to u_slot = end (slot 0: e0 on boundary, slot 1: e1 on boundary)."""
    imgs = interval_images(eta0, etal, l)
    x = 0.37 * l
    u = [end, x] if slot == 0 else [x, end]
    tot = 0.0
    for (sg, off), w in imgs(0, u):
        xx = u[0] - sg * u[1] - off
        c = w * Pcoef(t, xx)
        tot += (c if slot == 1 else -sg * c)  # du_0 coefficient if e1 fixed, du_1 coefficient if e0 fixed
    return tot


l = 1.3
for (eta0, etal) in [(-1, -1), (1, 1), (-1, 1), (1, -1)]:
    bc = all(abs(pullback_bc(0.8, eta0, etal, l, end, slot)) < 1e-12
             for end, h in ((0.0, eta0), (l, etal)) for slot in (0, 1) if (slot == 1 and h == -1) or (slot == 0 and h == 1))
    vals = [interval_quad([ta_, tb_], eta0, etal, l) for (ta_, tb_) in [(0.3, 0.5), (1.0, 2.0), (4.0, 7.0)]]
    check("B1 eta_0=%+d eta_l=%+d  b.c. pullbacks vanish; R_int = %+.1f at t=(0.3,0.5),(1,2),(4,7)" % (eta0, etal, (eta0 + etal) / 2),
          bc and all(abs(v - (eta0 + etal) / 2) < 1e-7 for v in vals), " ".join("%.10f" % v for v in vals))

print("-" * 100)
print("[C] 3d N=2 chiral bubble at (H,T) = (1,1): hol root z_0 = 0, source e^{lambda z_1}; boundary u_0,u_1 in [0,inf)")
print("    convention: int_{X_b} f [dzbar_1][du_0 du_1] ^ omega = (int f dmu) omega  (= vertex blocks [du_0][dz_1 dzbar_1 du_1] after dz_1 ^, sign +1)")


def bubble_formula(t, lam, eta, kap, with_bdry=True):
    E = [(0, 1), (1, 0)]
    dh = {"kind": "hol", "fixed": {0: (0, 0)}, "source": {1: lam}, "anti": {}}
    dirs = [dh]
    if with_bdry:
        dirs.append({"kind": "real", "fixed": {}, "source": {0: kap[0], 1: kap[1]}, "eta": (eta, eta)})
    tot, _, _ = formula_total(2, E, list(t), dirs)
    out = {0: 0j, 1: 0j}
    for (U, ex), f in tot.items():
        w = float(U[0]) ** -1 * (float(U[1]) ** -0.5 if with_bdry else 1.0) * math.exp(float(ex.re))
        for msk, c in f.items():
            if msk in (1, 2):  # dt_a, dt_b only (no dzbar_0 spectator)
                out[msk - 1] += qf(c) * w
    return out


# literal 3d integrand: p^h_a p^r_a p^h_b p^r_b, generators order [dzb1, du0, du1, dta, dtb]
GEN = {"dzb1": 0, "du0": 1, "du1": 2, "dta": 3, "dtb": 4}


def perm_sign(seq):
    s, a = 1, list(seq)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] > a[j]:
                s = -s
    return s


def literal_3d(t, lam, eta, kap, H2D=True):
    tA, tB = float(t[0]), float(t[1])
    # hol 1-forms: list of (gen, kind) with kind in {'g', 'gz'}: coefficient g_e or zbar_1 g_e times constant
    ph_a = [("dzb1", -1.0, 0), ("dta", 1.0 / tA, 1)]       # -g_a dzb1 + (zbar_1/t_a) g_a dt_a
    ph_b = [("dzb1", 1.0, 0), ("dtb", -1.0 / tB, 1)]       #  g_b dzb1 - (zbar_1/t_b) g_b dt_b
    # real 1-forms: (gen, function of u)
    A = lambda tt, x: Pcoef(tt, x)
    pr_a = [("du0", lambda u: A(tA, u[0] - u[1]) + eta * A(tA, u[0] + u[1])),
            ("du1", lambda u: -A(tA, u[0] - u[1]) + eta * A(tA, u[0] + u[1]))]
    pr_b = [("du0", lambda u: -A(tB, u[1] - u[0]) + eta * A(tB, u[1] + u[0])),
            ("du1", lambda u: A(tB, u[1] - u[0]) + eta * A(tB, u[1] + u[0]))]
    # hol integrals int g_a g_b zbar^k e^{lam z} d^2z/pi ;  g_e = e^{-|z|^2/t_e}/t_e
    a_ = 1 / tA + 1 / tB

    def hol(k):
        def fr(y, x):
            z = complex(x, y)
            v = math.exp(-a_ * (x * x + y * y)) / (tA * tB) * np.exp(lam * z) * (np.conj(z) if k else 1.0) / math.pi
            return v
        R = 7.0 / math.sqrt(a_) + abs(lam) / a_
        re = integrate.dblquad(lambda y, x: np.real(fr(y, x)), -R, R, -R, R, epsabs=1e-12, epsrel=1e-10)[0]
        im = integrate.dblquad(lambda y, x: np.imag(fr(y, x)), -R, R, -R, R, epsabs=1e-12, epsrel=1e-10)[0]
        return complex(re, im)

    cut = 9.0 * math.sqrt(max(tA, tB)) + 3.0

    def real(fa, fb):
        def f(y, x):
            u = [x, y]
            return fa(u) * fb(u) * math.cos(2 * kap[0] * x) * math.cos(2 * kap[1] * y) / math.pi
        return integrate.dblquad(f, 0, cut, 0, cut, epsabs=1e-12, epsrel=1e-10)[0]

    H = {0: hol(0), 1: hol(1)}
    out = {0: 0j, 1: 0j}
    for (ga, ca, ka) in ph_a:
        for (ra, fa) in pr_a:
            for (gb, cb, kb) in ph_b:
                for (rb, fb) in pr_b:
                    gens = [ga, ra, gb, rb]
                    if len(set(gens)) < 4 or "dzb1" not in gens or "du0" not in gens or "du1" not in gens:
                        continue
                    dt = [g for g in gens if g.startswith("dt")][0]
                    s = perm_sign([GEN[g] for g in gens])
                    if ka + kb != 1:
                        continue  # one zbar factor exactly (zbar^0 terms have no dt; zbar^2 has two dt)
                    out[GEN[dt] - 3] += s * ca * cb * H[1] * real(fa, fb)
    return out


cases = [((Fr(1), Fr(1)), Fr(1), (0, 0)), ((Fr(2, 3), Fr(5, 2)), Fr(3, 2), (0, 0)), ((Fr(2, 3), Fr(5, 2)), Fr(1, 2), (Fr(1, 2), Fr(-1, 3)))]
for (t, lam, kap) in cases:
    for eta in (1, -1):
        F3 = bubble_formula(t, lam, eta, kap)
        F2 = bubble_formula(t, lam, eta, kap, with_bdry=False)
        R = eval_expo_dict(boundary_factor_closed(2, cyc(2), t, (eta, eta), kap))
        okF = all(abs(F3[i] - (-R) * F2[i]) < 1e-13 for i in (0, 1))
        check("C1 t=%s lam=%s kappa=%s eta=%+d  route F: omega_3d = -R(eta,kappa) * omega_2d (s = -1)" % (
            tuple(map(str, t)), lam, tuple(map(str, kap)), eta), okF,
            "dt_a: %.12f / %.12f   dt_b: %.12f / %.12f" % (F3[0].real, F2[0].real, F3[1].real, F2[1].real))
        if t == (Fr(2, 3), Fr(5, 2)):
            L3 = literal_3d(t, float(lam), eta, [float(x) for x in kap])
            check("C2 t=%s lam=%s kappa=%s eta=%+d  route Q (literal wedge, quadrature) = route F" % (
                tuple(map(str, t)), lam, tuple(map(str, kap)), eta),
                all(abs(L3[i] - F3[i]) < 1e-7 for i in (0, 1)),
                "Q: %.10f %.10f   F: %.10f %.10f" % (L3[0].real, L3[1].real, F3[0].real, F3[1].real))
# closed form of omega_2d: lambda_1 (t_b dt_a - t_a dt_b)/(t_a+t_b)^2 * c2 ; read c2 from route F, check homogeneity / closedness
t = (Fr(2, 3), Fr(5, 2))
F2 = bubble_formula(t, Fr(1), 1, (0, 0), with_bdry=False)
U = float(t[0] + t[1])
c2a = F2[0].real / (float(t[1]) / U ** 2)
c2b = F2[1].real / (-float(t[0]) / U ** 2)
check("C3 omega_2d = c lambda_1 (t_b dt_a - t_a dt_b)/U^2 = c lambda_1 ds,  s = t_a/U ;  c = %+.0f" % c2a, abs(c2a - c2b) < 1e-14 and abs(abs(c2a) - 1) < 1e-14)
c2 = round(c2a)
# Schwinger integration: RP^1_{>0} oriented by iota_E dt_a dt_b = t_a dt_b - t_b dt_a ; on t_a = s, t_b = 1 - s : -ds
K2 = -c2 * 1.0  # int over s in [0,1] of c ds, orientation -ds
Kpoly = htk.kernel_exact(polygon(2), [[1]], T=0)  # htk root = vertex 1, lambda_0 = 1 = -lambda_1 (our lambda_1 = 1 at root 0)
check("C4 K_2d(lambda_1) = int_{RP^1} omega_2d = %+d lambda_1 ;  htk polygon(2) (root 1, lambda_0 = 1) K = %s" % (K2, Kpoly),
      K2 == 1 and Kpoly == -1, "relabel 0<->1: (-1)^D = -1 (CONVENTIONS 2.2); lambda_0 -> lambda_1")
for eta in (1, -1):
    F3 = bubble_formula(t, Fr(1), eta, (0, 0))
    a3, b3 = F3[0].real, F3[1].real
    closed = abs(float(t[0]) * a3 + float(t[1]) * b3) < 1e-15
    K3 = integrate.quad(lambda s: -(bubble_formula((Fr(s).limit_denominator(10**9), 1 - Fr(s).limit_denominator(10**9)), Fr(1), eta, (0, 0))[0].real
                                    - bubble_formula((Fr(s).limit_denominator(10**9), 1 - Fr(s).limit_denominator(10**9)), Fr(1), eta, (0, 0))[1].real),
                        0.0, 1.0, epsabs=1e-12, limit=40)[0]
    check("C5 eta=%+d  iota_E omega_3d = 0;  K_3d = int_{RP^1} omega_3d = %.12f = -eta/2 * K_2d" % (eta, K3),
          closed and abs(K3 - (-eta / 2) * K2) < 1e-10)
# epsilon-face (anomaly) form: faces t_a = eps, t_b = eps of [eps, L]^2, L -> inf
for eta in (1, -1):
    eps, Lc = 1e-3, 1e6

    def om(ta_, tb_):
        U_ = ta_ + tb_
        return (-eta / 2) * c2 * (tb_ / U_ ** 2), (-eta / 2) * c2 * (-ta_ / U_ ** 2)
    # boundary of [eps,L]^2 counterclockwise in (t_a, t_b): bottom t_b = eps (dt_a), right t_a = L, top t_b = L, left t_a = eps
    bot = integrate.quad(lambda x: om(x, eps)[0], eps, Lc, limit=200, points=[1e-2, 1, 10, 1e2, 1e3, 1e4])[0]
    left = -integrate.quad(lambda y: om(eps, y)[1], eps, Lc, limit=200, points=[1e-2, 1, 10, 1e2, 1e3, 1e4])[0]
    right = integrate.quad(lambda y: om(Lc, y)[1], eps, Lc, limit=200)[0]
    top = -integrate.quad(lambda x: om(x, Lc)[0], eps, Lc, limit=200)[0]
    tot = bot + left + right + top
    check("C6 eta=%+d  d(omega)=0: boundary of [eps,L]^2 integrates to 0; UV faces carry %.6f -> -(-eta/2)K_2d orientation of RP^1" % (eta, bot + left),
          abs(tot) < 1e-6 and abs((bot + left) - (eta / 2) * 1.0) < 2e-3, "faces UV=%.6f IR=%.6f" % (bot + left, right + top))

print("-" * 100)
print("[D] (H,1) polygon C_{H+1}, uniform eta: omega^{(H,1)}_bdry = s_H R omega^{(H,0)} with R = eta/2 (route F, exact)")


def polygon_formula(H, t, lam, eta=None):
    m = H + 1
    E = cyc(m)
    dirs = []
    for i in range(H):
        dirs.append({"kind": "hol", "fixed": {m - 1: (0, 0)}, "source": {v: lam[v][i] for v in range(m - 1)}, "anti": {}})
    if eta is not None:
        dirs.append({"kind": "real", "fixed": {}, "source": {v: 0 for v in range(m)}, "eta": (eta,) * m})
    tot, _, _ = formula_total(m, E, list(t), dirs)
    out = {}
    for (U, ex), f in tot.items():
        w = Fr(1)
        for i in range(H):
            w /= U[i]
        sq = Fr(1)
        if eta is not None:
            r = math.isqrt(int(U[H]))
            assert Fr(r * r) == U[H]
            sq = Fr(1, r)
        for msk, c in f.items():
            if msk < (1 << m):
                out[msk] = out.get(msk, QI(0)) + c * w * sq * QI(1)
    return {k: v for k, v in out.items() if v}


sH = {}
for H in (1, 2, 3, 4, 5):
    m = H + 1
    t = [Fr(k + 2, k + 1) for k in range(m)]
    lam = [[Fr((3 * v + 2 * i) % 7 + 1, (v + i) % 3 + 1) * (1 if (v + i) % 2 else -1) for i in range(H)] for v in range(m - 1)]
    F0 = polygon_formula(H, t, lam)
    ok, ratios = True, set()
    for eta in (1, -1):
        F1 = polygon_formula(H, t, lam, eta)
        for k in set(F0) | set(F1):
            a, b = F1.get(k, QI(0)), F0.get(k, QI(0))
            if b == QI(0):
                ok = ok and a == QI(0)
                continue
            r = a / b
            ratios.add((eta, r.re, r.im))
    rs = {(e, r) for e, r, i in ratios}
    s_ = {Fr(r) / Fr(e, 2) for e, r in rs}
    good = ok and len(s_) == 1 and all(i == 0 for _, _, i in ratios)
    sH[H] = list(s_)[0] if good else None
    check("D1 H=%d  C_%d at (H,1) half-space / C_%d at (H,0): ratio = s_H * eta/2 for every dt-monomial, s_H = %s" % (H, m, m, sH[H]),
          good, "monomials=%d" % len(F0))


# orientation: formula order [dzb^1_b]..[dzb^H_b][du_b] ^ omega, with vertex volumes  ^_{v != root} d^H z_v  in front,
# versus vertex blocks  [du_root] ^ prod_{v != root} (d^Hz_v d^Hzbar_v du_v)  and  2d blocks prod_{v != root}(d^Hz_v d^Hzbar_v)
def block_sign(H, nv):
    nb = nv - 1
    # generators: z(i,v) dz, zb(i,v) dzbar, u(v); formula order: [z(1,v)...z(H,v) for v] + [zb(1,v) for v] + ... + [u(v) for all v]
    fo = [("z", i, v) for v in range(nb) for i in range(H)] + [("zb", i, v) for i in range(H) for v in range(nb)] + [("u", 0, v) for v in range(nv)]
    # u-vertex order in the boundary direction: vertices 0..nv-1 with the root nv-1 (formula: V_b = all vertices in order)
    root = nv - 1  # vertex-order blocks; the root block is reduced to [du_root] (its d^Hz d^Hzbar is the boundary measure)
    blk = [g for v in range(nv) for g in ([("u", 0, v)] if v == root else
                                          [("z", i, v) for i in range(H)] + [("zb", i, v) for i in range(H)] + [("u", 0, v)])]
    fo2 = [("z", i, v) for v in range(nb) for i in range(H)] + [("zb", i, v) for i in range(H) for v in range(nb)]
    blk2 = [g for v in range(nb) for g in ([("z", i, v) for i in range(H)] + [("zb", i, v) for i in range(H)])]
    idx = {g: k for k, g in enumerate(blk)}
    idx2 = {g: k for k, g in enumerate(blk2)}
    return perm_sign([idx[g] for g in fo]) * perm_sign([idx2[g] for g in fo2])


check("D3 s_H = (-1)^{H^2(H+1)/2} (reorder_sign difference: C(H+1,2) H + H(H+1)), H = 1..5",
      all(sH[H] == (-1) ** (H * H * (H + 1) // 2) for H in sH), str(sH))
for H in (1, 2, 3, 4, 5):
    if sH[H] is not None:
        sb = block_sign(H, H + 1)
        print("     H=%d  s_H (formula order) = %+d ; block-orientation conversion %+d ; s_H^phys = %+d" % (H, sH[H], sb, sH[H] * sb))
check("D2 H=1: s_1^phys = -1 (= C1)", sH[1] is not None and sH[1] * block_sign(1, 2) == -1)

print("-" * 100)
print("[E] normalization: closed slot, flux of the 3d and 2d propagators")
u_, t_, c_ = sp.symbols("u t c", positive=True)
f = t_ ** sp.Rational(-1, 2) * sp.exp(-u_ ** 2 / t_)
dclos = sp.simplify(sp.diff(f, t_) + sp.diff(c_ * u_ / t_ * f, u_))  # d[f (du - c u/t dt)] = (d_t f + d_u(c u f/t)) dt^du
sol = sp.solve(sp.simplify(dclos / f * t_ ** 2), c_)
check("E1 d[t^{-1/2} e^{-u^2/t}(du - c (u/t) dt)] = 0  <=>  c = 1/2  (c = 1 of BOUNDARY.md is not closed; m_d = 0 quantities are c-independent)",
      sol == [sp.Rational(1, 2)], "d-coefficient = %s" % sp.factor(dclos))
# 3d HT form with c_real = 1/2: closed mod dz; flux through S^2 of dz ^ P_3 equals flux of dz ^ P_2 through S^1
x, y, uu3, tt3 = sp.symbols("x y u t", real=True)
zb = x - sp.I * y
r2 = x ** 2 + y ** 2 + uu3 ** 2
gam = sp.simplify(sp.integrate(tt3 ** sp.Rational(-5, 2) * sp.exp(-1 / tt3), (tt3, 0, sp.oo)))
check("E2 int_0^inf t^{-5/2} e^{-r^2/t} dt = Gamma(3/2)/r^3", sp.simplify(gam - sp.sqrt(sp.pi) / 2) == 0)
# P_3 = pi^{-3/2} (sqrt(pi)/2) r^{-3} [ (u/2) dzbar - zbar du ]  (fiber sign common to 2d and 3d)
th, ph = sp.symbols("theta phi", real=True)
X = sp.sin(th) * sp.cos(ph)
Y = sp.sin(th) * sp.sin(ph)
Uu = sp.cos(th)
# dz ^ [(u/2) dzbar - zbar du] on the unit sphere, outward flux density: dz^dzbar = -2i dx^dy, dz^du = (dx + i dy)^du
Fx = -(X - sp.I * Y) * sp.I          # coefficient of dy^du : from -zbar dz^du = -zbar (dx^du + i dy^du)
Fy = (X - sp.I * Y)                   # coefficient of du^dx : -zbar dx^du = +zbar du^dx
Fu = (Uu / 2) * (-2 * sp.I)           # (u/2) dz^dzbar
flux_density = sp.simplify(Fx * X + Fy * Y + Fu * Uu)
flux3 = sp.simplify(sp.integrate(sp.integrate(flux_density * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)))
flux3 *= sp.pi ** sp.Rational(-3, 2) * sp.sqrt(sp.pi) / 2
# 2d: P_2 = pi^{-1} * (int t^{-2} e^{-|z|^2/t} dt) * (-zbar) = -pi^{-1}/z ; flux of dz ^ P_2 through |z| = 1
flux2 = sp.simplify(sp.integrate((-1 / sp.pi) * sp.I, (ph, 0, 2 * sp.pi)))  # dz/z = i dphi on |z| = 1
check("E3 flux(dz^P_3, S^2) = flux(dz^P_2, S^1) = %s  =>  3d and 2d propagators carry the same constant" % sp.simplify(flux3),
      sp.simplify(flux3 - flux2) == 0, "3d %s  2d %s" % (sp.simplify(flux3), flux2))

print("-" * 100)
print("[F] physical value")
print("    Theta_bdry = s R Theta_2d = -(eta/2) Theta_2d ;  Theta_2d = 2d (1,0) bubble anomaly of the same letters (beta gamma in V)")
print("    N (Psi| = 0, eta = -1):  Theta_bdry = +1/2 Theta_(beta gamma) ;  D (Phi| = 0, eta = +1):  Theta_bdry = -1/2 Theta_(beta gamma)")
print("    kappa^tw_1(beta gamma, V) = Tr_V/(2 pi i)  [NORMALIZATION.md 1.6]  =>  kappa_bdry = -(eta/2) Tr_V/(2 pi i)")
print("    N-N interval: R_int = -1 => +1 beta gamma (CDG 4.2: N at both ends gives the beta gamma system);  D-D: -1 beta gamma = +1 bc")
print("=" * 100)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NPASS, NFAIL, time.time() - T0))
