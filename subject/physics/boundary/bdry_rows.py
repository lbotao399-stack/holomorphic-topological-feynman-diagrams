#!/usr/bin/env python3
r"""PLAN section 10 boundary / defect rows: Poisson sigma model wedge on the upper half plane (odd vertex),
(1,2) one-loop boundary triangle, 4d Chern-Simons exchange between a boundary ray and a parallel line.
Record: subject/physics/boundary/BOUNDARY_THEORIES.md section 3.

route F : subject/foundations/boundary/check_boundary.formula_total (thm:bdry pattern sum, exact rationals);
route A : angle / area closed forms;  route Q : literal image forms, scipy quadrature.

usage (REPO root): python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary/bdry_rows.py
"""
import sys

sys.dont_write_bytecode = True
import math
import time
from fractions import Fraction as Fr
from pathlib import Path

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
NP, NF = 0, 0


def check(name, ok, detail=""):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""))


def qf(x):
    x = QI.of(x)
    return complex(float(x.re), float(x.im))


def fr(x):
    return Fr(x).limit_denominator(10 ** 12)


def evaluate(tot, kinds, mask):
    """sum over (U, expo) of coeff(mask) prod_a U_a^{-w_a} e^{expo};  w = 1 (hol), 1/2 (real)."""
    val = 0j
    for (U, ex), f in tot.items():
        c = f.get(mask)
        if c is None:
            continue
        w = 1.0
        for Ua, k in zip(U, kinds):
            w *= float(Ua) ** (-1.0 if k == "hol" else -0.5)
        val += qf(c) * w * complex(math.exp(float(ex.re)) * math.cos(float(ex.im)), math.exp(float(ex.re)) * math.sin(float(ex.im)))
    return val


print("bdry_rows.py")
print("=" * 100)
print("[P] Poisson sigma model, (H,T) = (0,2), upper half plane y >= 0: wedge graph v -> L, v -> R, L = 0, R = 1 on the boundary")
print("    Kontsevich: phi(p,h) = arg(h-p) - arg(h-pbar)  <=>  image slot with eta = +1, e0 = v (tail); chi_v = (-1)^{out(v)} eta^2 = +1 (odd)")
# route A: phi(p,0) = 2 alpha_L, phi(p,1) = 2 alpha_R, (alpha_L, alpha_R) : H -> {0 < alpha_L < alpha_R < pi} bijective
I_A = Fr(4) * Fr(1, 2) / 4  # (1/4pi^2) * 4 * area(pi^2/2)
yy, xx = sp.symbols("y x", positive=True)
# dalpha_L ^ dalpha_R = y/(r_L^2 r_R^2) dx dy  (sympy)
aL = sp.atan2(yy, xx)
xr = sp.Symbol("x", real=True)
aL = sp.atan2(yy, xr)
aR = sp.atan2(yy, xr - 1)
jac = sp.simplify(sp.diff(aL, xr) * sp.diff(aR, yy) - sp.diff(aL, yy) * sp.diff(aR, xr))
check("P1 d alpha_L ^ d alpha_R = y dx dy /(r_L^2 r_R^2)", sp.simplify(jac - yy / ((xr ** 2 + yy ** 2) * ((xr - 1) ** 2 + yy ** 2))) == 0, str(jac))


def dens(y, x):
    return y / ((x * x + y * y) * ((x - 1) ** 2 + y * y))


IQ = 4 / (4 * math.pi ** 2) * integrate.dblquad(dens, -math.inf, math.inf, 0, math.inf, epsabs=1e-11, epsrel=1e-10)[0]
check("P2 route A: I_wedge = (2pi)^{-2} int_H dphi_L ^ dphi_R = 4 area/(4 pi^2) = 1/2 ; quadrature", I_A == Fr(1, 2) and abs(IQ - 0.5) < 1e-8,
      "A=%s Q=%.10f" % (I_A, IQ))
# negative controls (route Q)
I_noimg = 1 / (4 * math.pi ** 2) * integrate.dblquad(dens, -math.inf, math.inf, 0, math.inf, epsabs=1e-11, epsrel=1e-10)[0]
I_plain = integrate.dblquad(lambda y, x: dens(y, x) if y > 0 else -dens(-y, x), -math.inf, math.inf, -math.inf, math.inf, epsabs=1e-11)[0]
check("P3 controls: no image term -> 1/8 ; eta = -1 (arg(h-p)+arg(h-pbar)) -> pullback (1+eta) = 0 ; unfolding as an even vertex (int over R^2) -> 0",
      abs(I_noimg - 0.125) < 1e-8 and abs(I_plain) < 1e-8, "no-image %.10f  R^2 %.2e" % (I_noimg, I_plain))


# route F: thm:bdry with projected source c_v = (e^{2 i k y} - chi e^{-2 i k y})/2 = i sin(2 k y) (chi = +1), then
#          int_0^inf f = (1/2) int_R sgn(y) f ,  sgn y = (2/pi) int_0^inf sin(2 k y) dk/k  =>  int_0^inf f = (1/pi) int_0^inf dk/k (-2 i) R(k)
def psm_formula(tL, tR, kap, eta=1):
    E = [(0, 1), (0, 2)]
    dx = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(1)}, "source": {0: 0}, "eta": None}
    dy = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(0)}, "source": {0: kap}, "eta": (eta, eta)}
    tot, _, _ = formula_total(3, E, [tL, tR], [dx, dy])
    return evaluate(tot, ["real", "real"], 0b11)


def psm_F(tL, tR, eta=1):
    g = lambda k: (psm_formula(fr(tL), fr(tR), fr(k), eta) * (-2j) / (math.pi * k)).real if k > 0 else 0.0
    return integrate.quad(g, 0, math.inf, epsabs=1e-13, limit=200)[0]


def J_report(tL, tR):
    R = tL + tR
    return (tL * tR) ** -0.5 * math.exp(-1 / R) / (2 * math.pi ** 1.5 * R ** 1.5)


rat = []
for (tL, tR) in [(0.5, 0.5), (1.0, 3.0), (0.2, 2.5), (4.0, 0.7)]:
    rat.append(psm_F(tL, tR) / J_report(tL, tR))
c0 = rat[0]
check("P4 route F (thm:bdry at kappa != 0, odd vertex, sgn via kappa-integral) / J(t_L,t_R) = const = 4 pi (measure pi^{-1}, c = 1 slots)",
      all(abs(r - c0) < 1e-7 for r in rat) and abs(abs(c0) - 4 * math.pi) < 1e-7, " ".join("%.10f" % r for r in rat))
IJ = integrate.dblquad(lambda b, a: 4 * a * b * J_report(a * a, b * b), 0, math.inf, 0, math.inf, epsabs=1e-12)[0]  # t = a^2
check("P5 int J dt_L dt_R = B(1/2,1/2) Gamma(1/2)/(2 pi^{3/2}) = 1/2  =>  I_wedge = 1/2 (BK coefficient 1 at O(hbar))", abs(IJ - 0.5) < 1e-8, "%.10f" % IJ)
check("P6 control: route F with eta = -1 vanishes identically", abs(psm_formula(Fr(1), Fr(3), Fr(1), -1)) < 1e-15)
# control: kappa -> 0 (plain integral of thm:bdry, i.e. projected source at kappa = 0) gives 0 for an odd vertex
check("P7 control: odd vertex, kappa = 0: thm:bdry projected source c_v = 0 => plain formula returns 0 != 1/2",
      abs(psm_formula(Fr(1), Fr(3), Fr(0))) < 1e-15)

print("-" * 100)
print("[T] (H,T) = (1,2) one-loop boundary polygon: hol + bulk real (root fixed) + boundary real (all vertices in [0,inf))")


def poly_forms(m, t, lam, eta=None, kap=None):
    E = [(k, (k + 1) % m) for k in range(m)]
    dirs = [{"kind": "hol", "fixed": {m - 1: (0, 0)}, "source": {v: lam[v] for v in range(m - 1)}, "anti": {}},
            {"kind": "real", "fixed": {m - 1: Fr(0)}, "source": {v: (kap[v] if kap else 0) for v in range(m - 1)}, "eta": None}]
    kinds = ["hol", "real"]
    if eta is not None:
        dirs.append({"kind": "real", "fixed": {}, "source": {v: 0 for v in range(m)}, "eta": (eta,) * m})
        kinds.append("real")
    tot, _, _ = formula_total(m, E, list(t), dirs)
    out = {}
    for (U, ex), f in tot.items():
        for msk, c in f.items():
            if msk < (1 << m):
                w = 1.0
                for Ua, k in zip(U, kinds):
                    w *= float(Ua) ** (-1.0 if k == "hol" else -0.5)
                out[msk] = out.get(msk, 0j) + qf(c) * w * math.exp(float(ex.re))
    return out


for m in (2, 3, 4):
    t = [Fr(k + 3, k + 2) for k in range(m)]
    lam = [Fr(2 * v + 1, 3) for v in range(m - 1)]
    z0 = poly_forms(m, t, lam) == {} and all(poly_forms(m, t, lam, eta) == {} for eta in (1, -1))
    check("T0 C_%d at (1,1) and at (1,2) half-space, topological sources 0: form = 0 identically (m_r = 1 odd, <x> = 0)" % m, z0)
    kap = [Fr(v + 1, 2) * (-1) ** v for v in range(m - 1)]
    F0 = poly_forms(m, t, lam, kap=kap)
    ok, rs = True, set()
    for eta in (1, -1):
        F1 = poly_forms(m, t, lam, eta, kap=kap)
        for k in set(F0) | set(F1):
            a, b = F1.get(k, 0j), F0.get(k, 0j)
            if abs(b) < 1e-300:
                ok = ok and abs(a) < 1e-14
                continue
            rs.add(round((a / b).real / (eta / 2), 12))
    if not F0:
        check("T1 C_%d at (1,1) and (1,2) half-space, bulk kappa != 0: both forms = 0 identically (ds ^ ds, rank-1 Schwinger form)" % m,
              ok and not rs)
        continue
    check("T1 C_%d at (1,2) half-space / C_%d at (1,1), bulk kappa != 0: ratio = s eta/2 on every dt-monomial, s = %s" % (m, m, sorted(rs)), ok and len(rs) == 1,
          "monomials %d" % len(F0))
K3 = htk.kernel_exact(polygon(3), [[1], [2]], T=1)
K3b = htk.kernel_exact(polygon(3), [[Fr(2, 7)], [Fr(-5, 3)]], T=1)
check("T2 K^(1,1)(C_3) = 0 at kappa = 0 (htk, two source points)  =>  (1,2) one-loop boundary triangle = s (eta/2) K^(1,1)(C_3) = 0", K3 == 0 and K3b == 0,
      "%s %s" % (K3, K3b))

print("-" * 100)
print("[W] 4d CS, (H,T) = (1,2), boundary u >= 0 in R^2_(w,u) x C: line 1 along w at height h, z_1 = z;  ray 2 along u from u = 0, z_2 = 0")
print("    Manin triple g = l + l', b.c. A| in l (A_l'| = 0): <A_l A_l'> has eta = -1 for e0 = A_l end")
# literal slot product: theta^w theta^u theta^zbar, dzbar = 0 (both z fixed), w = s (line 1 vertex free), u_1 = u (ray, free)
s_, u_, h_, t_, zb_ = sp.symbols("s u h t zbar")
ds, du, dt = sp.symbols("ds du dt", commutative=False)


def wedge3(a, b, c):
    """a, b, c: dicts {generator: coeff}; returns coefficient of ds du dt in a^b^c."""
    order = {"ds": 0, "du": 1, "dt": 2}
    tot = 0
    for ga, ca in a.items():
        for gb, cb in b.items():
            for gc, cc in c.items():
                g = [ga, gb, gc]
                if len(set(g)) < 3:
                    continue
                p = [order[x] for x in g]
                sgn = 1
                for i in range(3):
                    for j in range(i + 1, 3):
                        if p[i] > p[j]:
                            sgn = -sgn
                tot += sgn * ca * cb * cc
    return sp.simplify(tot)


thw = {"ds": 1, "dt": -s_ / t_}                       # w_e0 - w_e1 = s - 0
thu_dir = {"du": -1, "dt": -(h_ - u_) / t_}           # u_e0 - u_e1 = h - u   (e0 = line 1, e1 = ray)
thu_img = {"du": 1, "dt": -(h_ + u_) / t_}            # u_e0 + u_e1 = h + u
thz = {"dt": -zb_ / t_}                                # zbar_e0 - zbar_e1 = zbar, dzbar = 0
cd = wedge3(thw, thu_dir, thz)
ci = wedge3(thw, thu_img, thz)
check("W1 literal wedge: direct coefficient of ds du dt = %s, image = %s: relative sign -1 (times eta)" % (cd, ci), sp.simplify(cd + ci) == 0)
# after the t-integral, int_0^inf t^{-3} e^{-r^2/t} dt = 1/r^4 (t^{-1/2} t^{-1/2} t^{-1} prefactor and the 1/t in thz)
tt = sp.Symbol("tt", positive=True)
rr = sp.Symbol("r", positive=True)
check("W2 int_0^inf t^{-3} e^{-r^2/t} dt = r^{-4}", sp.simplify(sp.integrate(tt ** -3 * sp.exp(-rr ** 2 / tt), (tt, 0, sp.oo)) - rr ** -4) == 0)


def exch_Q(h, a2, eta):
    """int_R ds int_0^inf du [ 1/(s^2+(h-u)^2+a2)^2 - eta/(s^2+(h+u)^2+a2)^2 ] (common factor zbar/pi^2 dropped); a2 = |z|^2"""
    f = lambda u, s: 1 / (s * s + (h - u) ** 2 + a2) ** 2 - eta / (s * s + (h + u) ** 2 + a2) ** 2
    return integrate.dblquad(f, -math.inf, math.inf, 0, math.inf, epsabs=1e-12, epsrel=1e-10)[0]


def exch_full(a2):
    return math.pi / a2


def exch_strip(h, a2):
    return math.pi * h / (a2 * math.sqrt(h * h + a2))


for (h, a2) in [(0.5, 1.0), (2.0, 0.3), (1.0, 4.0)]:
    qm, qp = exch_Q(h, a2, -1), exch_Q(h, a2, +1)
    q0 = exch_Q(h, a2, 0)
    check("W3 h=%.1f |z|^2=%.1f  eta=-1 (A_l on line, A_l' on ray): full = pi/|z|^2 ;  eta=+1: strip, ratio h/sqrt(h^2+|z|^2)" % (h, a2),
          abs(qm - exch_full(a2)) < 1e-8 and abs(qp - exch_strip(h, a2)) < 1e-8,
          "Q(-1)=%.10f full=%.10f  Q(+1)=%.10f strip=%.10f" % (qm, exch_full(a2), qp, exch_strip(h, a2)))
    check("W4 h=%.1f |z|^2=%.1f  control without image: (full + strip)/2" % (h, a2), abs(q0 - (exch_full(a2) + exch_strip(h, a2)) / 2) < 1e-8,
          "%.10f" % q0)


# route F: formula_total; e0 = line 1 (fixed u = h, z = z), e1 = ray (fixed w = 0, z = 0, u free)
def exch_F(t, h, z, eta, bulk=False):
    dw = {"kind": "real", "fixed": {1: Fr(0)}, "source": {0: 0}, "eta": None}
    du_ = {"kind": "real", "fixed": {0: h}, "source": {1: 0}, "eta": None if bulk else (eta,)}
    dh = {"kind": "hol", "fixed": {0: (z, z.conjugate() if hasattr(z, "conjugate") else z), 1: (Fr(0), Fr(0))}, "source": {}, "anti": {}}
    tot, _, _ = formula_total(2, [(0, 1)], [t], [dw, du_, dh])
    return evaluate(tot, ["real", "real", "hol"], 0b1)


for (h, z) in [(Fr(1, 2), Fr(1)), (Fr(2), Fr(3, 2))]:
    a2 = float(z) ** 2
    vb = integrate.quad(lambda t: exch_F(fr(t), h, z, 0, bulk=True).real, 0, math.inf, limit=200)[0]
    vm = integrate.quad(lambda t: exch_F(fr(t), h, z, -1).real, 0, math.inf, limit=200)[0]
    vp = integrate.quad(lambda t: exch_F(fr(t), h, z, +1).real, 0, math.inf, limit=200)[0]
    check("W5 h=%s z=%s route F: eta=-1 (chi_ray = -1, covered) = bulk full line; times z constant" % (h, z), abs(vm - vb) < 1e-10,
          "F(-1)=%.12f bulk=%.12f  z*bulk=%.12f" % (vm, vb, vb * float(z)))
    check("W6 h=%s z=%s route F: eta=+1 (chi_ray = +1, odd) returns 0 != strip (not reached by the plain formula)" % (h, z), abs(vp) < 1e-12,
          "F(+1)=%.2e  true strip/full=%.10f" % (abs(vp), math.sqrt(1.0) * float(h) / math.sqrt(float(h) ** 2 + a2)))
print("    r_bdry(z,h) = sum_{l (x) l'} (1/z) + sum_{l' (x) l} (1/z) h/sqrt(h^2+|z|^2)   (color: t_a in l on line 1, dual t^a in l' on the ray, and swapped)")
print("=" * 100)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NP, NF, time.time() - T0))
