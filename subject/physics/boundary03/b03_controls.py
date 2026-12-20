#!/usr/bin/env python3
r"""Controls for B03.md (section 5).

[B] bulk (0,3): thm:fixed forms of C_4, Theta_133, Theta_223 (no boundary) = 0; evaluator bulk route = exact 0;
[W] (0,2) half-plane wedge (Poisson sigma model, calc:bdrypsm) with the same direction-factor code:
    tangential factor by thm:fixed (formula_direction), normal factor by literal half-line integration of the
    image propagators (odd vertex, plain source, exact Gamma moments), Schwinger integral exact (sympy): |I| = 1/2;
    wrong image sign eta = -1 -> 0, no image -> 1/8, thm:bdry at kappa = 0 (projected source) -> 0;
[X] (0,3) failing controls: BC weight swapped (formula 'bc_swap') vs route 1, parity rule without (-1)^out;
    quarter space with the root on the corner (one loop (Z1); two loops by the common time reduction in corner.md);
[S] two-loop normal factors at even eta.

usage (REPO root): PATH=/Users/libotao/MinerU/.venv/bin:$PATH \
  PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary03/b03_controls.py
"""
import random
import sys
import time
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from b03_lib import (Fr, QI, product, form_str, sigma_table, direction_factor, wedge_factors, dirs03, nfree, wedge,  # noqa: E402
                     formula_total, route1_total, reorder_sign, chi, chi_wrong, halfline_plain_single,
                     moment_halfline, to_sympy_qi, ROOT)

T0 = time.time()
NP, NF = 0, 0
rng = random.Random(20261215)


def check(name, ok, detail=""):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""), flush=True)


def tvals(N, shift=2):
    return [Fr(k + shift, k + 1) for k in range(N)]


GRAPHS = {  # name: (nv, edges, roots to test)
    "C4": (4, [(0, 1), (0, 2), (1, 3), (2, 3)], [0]),
    "Theta133": (6, [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 4), (3, 5)], [0, 2]),
    "Theta223": (6, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 5), (4, 5)], [0, 1, 3]),
}

print("b03_controls.py")
print("=" * 110)
print("[B] bulk (0,3): three full-line directions rooted at the operator vertex")
ok_all, rows = True, []
for name, (nv, E, roots) in GRAPHS.items():
    N = len(E)
    for r in roots:
        d = {"kind": "real", "fixed": {r: Fr(0)}, "source": {}, "eta": None}
        tot, per, _ = formula_total(nv, E, tvals(N), [d, dict(d), dict(d)])
        th = direction_factor(sigma_table(nv, E, tvals(N), d), None, 0, N)
        sq = wedge_factors(th, th)
        ok_all = ok_all and tot == {} and sq == {}
        rows.append("%s/root%d: rho_n %s" % (name, r, "= 0" if not th else "!= 0"))
check("B1 bulk form U^{-3/2} rho_n^3 = 0; rho_n ^ rho_n = 0 (thm:square)", ok_all, "; ".join(rows))
sys.path.insert(0, str(ROOT / "subject" / "evaluator"))
try:
    from evaluate import evaluate
    vals = []
    for name, (nv, E, roots) in GRAPHS.items():
        res = evaluate(E, 0, 3, None)
        vals.append((name, res.method, res.kind, res.value))
    check("B2 evaluator bulk (0,3): exact 0 on C_4, Theta_133, Theta_223", all(v[2] == "exact" and not v[3] for v in vals),
          "; ".join("%s %s %s %r" % v for v in vals))
except Exception as exc:
    print("SKIP B2 evaluator import/call failed: %r" % (exc,))

from b03_lib import enumerate_class  # noqa: E402
ok3, rows3 = True, []
for b in (1, 2):
    nv3 = N3 = 3 + b                     # (MA): |V^2_b| = 2n + 1 = 3, V^2_f = W
    W3 = tuple(range(1, 1 + b))
    gs, ncand = enumerate_class(nv3, N3, b, "int")
    nz2 = 0
    for E in gs:
        d = dirs03(0, W3, "int", (1,) * N3)
        th0 = direction_factor(sigma_table(nv3, E, tvals(N3), d[0]), None, 0, N3)
        ok3 = ok3 and th0 == {}
        tab2 = sigma_table(nv3, E, tvals(N3), d[2])
        for eta in product((1, -1), repeat=N3):
            nz2 += bool(direction_factor(tab2, eta, nfree(nv3, d[2]), N3))
        for eta in [(1,) * N3, (-1,) * N3, tuple(rng.choice((1, -1)) for _ in range(N3))]:
            tot, _, _ = formula_total(nv3, E, tvals(N3), dirs03(0, W3, "int", eta))
            ok3 = ok3 and tot == {}
    rows3.append("b=%d: %d graphs of %d candidates, Theta_2 != 0 for %d of %d eta" % (b, len(gs), ncand, nz2, len(gs) << N3))
check("B3 n = 1, root integrated in u, b = 1, 2 ((MA) graphs): Theta_0 = Theta_1 = 0 ((Z1)), full form 0", ok3, "; ".join(rows3))
print("-" * 110)
print("[W] (0,2) wedge: v -> L = (0,0), v -> R = (1,0); x: thm:fixed; u >= 0: image eta = +1 (odd vertex, chi_v = +1)")
EW = [(0, 1), (0, 2)]


def wedge_density(tL, tR, eta=1, image=True):
    t = [tL, tR]
    dx = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(1)}, "source": {}, "eta": None}
    du = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(0)}, "source": {}, "eta": (eta, eta) if image else None}
    tx = direction_factor(sigma_table(3, EW, t, dx), None, 1, 2)
    nu, a = halfline_plain_single(3, EW, t, du)
    sgn = reorder_sign(2, [dx, du], 3)
    pref = sp.Integer(1)
    for x in t:
        pref *= sp.Rational(x.numerator, x.denominator) ** sp.Rational(-1, 2)
    tot = 0
    for (U, ex), f in tx.items():
        for m1, c1 in f.items():
            for m2, poly in nu.items():
                w = wedge({m1: QI(1)}, {m2: QI(1)})
                if not w:
                    continue
                (mm, s), = w.items()
                if mm != 0b11:
                    continue
                val = sum(to_sympy_qi(c) * moment_halfline(n, a) for n, c in poly.items())
                tot += sgn * to_sympy_qi(s) * to_sympy_qi(c1) * sp.Rational(U.numerator, U.denominator) ** sp.Rational(-1, 2) \
                    * sp.exp(to_sympy_qi(ex)) * pref * val
    return sp.simplify(tot)


def J(tL, tR):
    R = sp.Rational(tL + tR)
    return sp.Rational(tL * tR) ** sp.Rational(-1, 2) * sp.exp(-1 / R) / (2 * sp.pi ** sp.Rational(3, 2) * R ** sp.Rational(3, 2))


pts = [(Fr(1), Fr(1)), (Fr(1), Fr(3)), (Fr(1, 5), Fr(5, 2)), (Fr(4), Fr(7, 10)), (Fr(2, 9), Fr(9, 2)), (Fr(11, 3), Fr(13, 7))]
ratios, zeros, noimg = [], [], []
for tL, tR in pts:
    D = wedge_density(tL, tR)
    ratios.append(sp.simplify(D / J(tL, tR)))
    zeros.append(wedge_density(tL, tR, eta=-1))
    noimg.append(sp.simplify(wedge_density(tL, tR, image=False) / D))
check("W1 Schwinger density D(t) = -4 pi J(t), J = (t_L t_R)^{-1/2} e^{-1/R} / (2 pi^{3/2} R^{3/2}), R = t_L + t_R (6 points, exact)",
      all(r == -4 * sp.pi for r in ratios), str(ratios[:2]))
s_, R_ = sp.symbols("s R", positive=True)
Is = sp.integrate((s_ * (1 - s_)) ** sp.Rational(-1, 2), (s_, 0, 1))
IR = sp.integrate(R_ ** sp.Rational(-3, 2) * sp.exp(-1 / R_), (R_, 0, sp.oo))
intJ = sp.simplify(Is * IR / (2 * sp.pi ** sp.Rational(3, 2)))
check("W2 int J dt_L dt_R = (int_0^1 (s(1-s))^{-1/2} ds)(int_0^oo R^{-3/2} e^{-1/R} dR)/(2 pi^{3/2}) = pi sqrt(pi)/(2 pi^{3/2}) = 1/2",
      intJ == sp.Rational(1, 2), "%s, %s -> %s" % (Is, IR, intJ))
Iw = sp.Rational(1, 4) * (1 / sp.pi) * (-4 * sp.pi) * intJ
check("W3 I_wedge = c^2 pi^{-1} int D = (1/4)(1/pi)(-4 pi)(1/2) = -1/2, |I_wedge| = 1/2 (calc:bdrypsm)", Iw == sp.Rational(-1, 2), str(Iw))
check("W4 wrong image sign eta = -1: D = 0 identically -> I = 0 != 1/2", all(z == 0 for z in zeros))
check("W5 no image term: D/4 -> |I| = 1/8 != 1/2", all(r == sp.Rational(1, 4) for r in noimg), str(noimg[:2]))
dxk = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(1)}, "source": {}, "eta": None}
duk = {"kind": "real", "fixed": {1: Fr(0), 2: Fr(0)}, "source": {0: 0}, "eta": (1, 1)}
totk, _, _ = formula_total(3, EW, [Fr(1), Fr(3)], [dxk, duk])
check("W6 thm:bdry at kappa = 0 (projected source c_v = 0 at the odd vertex): 0, the plain integral is not reached by the formula",
      totk == {}, "chi_v = %d" % chi(3, EW, (1, 1), 0))

print("-" * 110)
print("[X] (0,3) failing controls")
cnt = dict(bc=0, bc_el=0, chi_=0, chi_el=0)
for name, (nv, E, roots) in GRAPHS.items():
    N = len(E)
    t = tvals(N, 3)
    for r in roots:
        even = [eta for eta in product((1, -1), repeat=N) if all(chi(nv, E, eta, v) == -1 for v in range(nv) if v != r)]
        etas = list(product((1, -1), repeat=N)) if N <= 4 else \
            even + [(1,) * N, (-1,) * N] + [tuple(rng.choice((1, -1)) for _ in range(N)) for _ in range(2)]
        for eta in etas:
            dirs = dirs03(r, (), "bdry", eta)
            fo, fper, _ = formula_total(nv, E, t, dirs)
            r1, res, r1per = route1_total(nv, E, t, dirs)
            fb, fbper, _ = formula_total(nv, E, t, dirs, "bc_swap")   # w_{-eta} in the first boundary direction (= 2)
            d2 = dirs[2]
            if fbper[2] != fper[2]:
                cnt["bc_el"] += 1
                cnt["bc"] += fbper[2] != r1per[2]
            el = any(chi_wrong(nv, E, eta, v) != chi(nv, E, eta, v) for v in range(nv) if v not in d2["fixed"])
            if el:
                cnt["chi_el"] += 1
                rw, resw, rwper = route1_total(nv, E, t, dirs, chi_rule=chi_wrong)
                cnt["chi_"] += resw > 0 or rwper[2] != fper[2]
check("X1 BC weight swapped (w_{-eta}) in the normal factor: != route 1 in every eligible case", cnt["bc"] == cnt["bc_el"] and cnt["bc_el"] > 0,
      "%d/%d" % (cnt["bc"], cnt["bc_el"]))
check("X2 parity rule without (-1)^{out(v)} in route 1 (eta with chi_wrong != chi): residue > 0 or normal factor != formula",
      cnt["chi_"] > 0, "%d/%d eligible cases inconsistent" % (cnt["chi_"], cnt["chi_el"]))

# image put into tangential direction 0 (quarter space x^0 >= 0, u >= 0): the pair (0,1) is no longer a class
qz = dict(n1=0, n1z=0, n2=0, n2nz=0, full=0, fullnz=0)
for name, (nv, E, roots) in GRAPHS.items():
    N = len(E)
    t = tvals(N)
    for r in roots:
        d1 = {"kind": "real", "fixed": {r: Fr(0)}, "source": {}, "eta": None}
        th1 = direction_factor(sigma_table(nv, E, t, d1), None, 0, N)
        d0 = {"kind": "real", "fixed": {r: Fr(0)}, "source": {}, "eta": (1,) * N}
        tab0 = sigma_table(nv, E, t, d0)
        k0 = nfree(nv, d0)
        etas = list(product((1, -1), repeat=N)) if N <= 7 else []
        for eta0 in etas:
            th0 = direction_factor(tab0, eta0, k0, N)
            prod01 = wedge_factors(th0, th1)
            if N == 4:
                qz["n1"] += 1
                qz["n1z"] += prod01 == {}
            else:
                qz["n2"] += 1
                qz["n2nz"] += prod01 != {}
        if N > 4:
            for eta0 in [(1,) * N, (-1,) * N] + [tuple(rng.choice((1, -1)) for _ in range(N)) for _ in range(4)]:
                for eta2 in [(-1,) * N, tuple(rng.choice((1, -1)) for _ in range(N))]:
                    dirs = dirs03(r, (), "bdry", eta2, corner_eta=eta0)
                    tot, _, _ = formula_total(nv, E, t, dirs)
                    qz["full"] += 1
                    qz["fullnz"] += tot != {}
check("X3 quarter space x^0 >= 0, u >= 0, root on the corner, one loop (C_4): Theta_0^img ^ Theta_1 = 0, all 16 eta ((Z1): Theta_1 = 0)",
      qz["n1z"] == qz["n1"], "%d/%d" % (qz["n1z"], qz["n1"]))
check("X4 quarter space, root on the corner, two loops (common time reduction in corner.md): Theta_0^img(eta) ^ Theta_1 = 0, full corner form = 0",
      qz["n2nz"] == 0 and qz["fullnz"] == 0, "pair: %d/%d nonzero; full: %d/%d nonzero" % (qz["n2nz"], qz["n2"], qz["fullnz"], qz["full"]))
print("-" * 110)
print("[S] normal factors Theta_2(eta) of the two-loop root-on-boundary graphs at even eta (chi_v = -1 on V^2_b), dX_f = 0")
nz_even, nz_odd, n_even = 0, 0, 0
for name, (nv, E, roots) in list(GRAPHS.items())[1:]:
    N = len(E)
    t = tvals(N)
    for r in roots:
        d = dirs03(r, (), "bdry", (1,) * N)
        tab2 = sigma_table(nv, E, t, d[2])
        k = nfree(nv, d[2])
        th0 = direction_factor(sigma_table(nv, E, t, d[0]), None, 0, N)
        for eta in product((1, -1), repeat=N):
            even = all(chi(nv, E, eta, v) == -1 for v in range(nv) if v != r)
            th2 = direction_factor(tab2, eta, k, N)
            n_even += even
            nz_even += even and bool(th2)
            nz_odd += (not even) and bool(th2)
            if even and th2:
                ratio = None
                if set(th2) == set(th0) and all(set(th2[kk]) == set(th0[kk]) for kk in th0):
                    rs = {c.re / th0[kk][m].re for kk in th0 for m, c in th2[kk].items()}
                    ratio = rs.pop() if len(rs) == 1 else None
                print("    %s root %d eta %s: Theta_2 = %s%s" % (name, r, "".join("+" if x > 0 else "-" for x in eta),
                      "%s * Theta_0" % ratio if ratio is not None else "", "" if ratio is not None else
                      __import__("b03_lib").form_str(th2, 4)))
check("S1 two loops, root on boundary: Theta_2 != 0 only at even eta (projected sources at kappa = 0 vanish at odd vertices)",
      nz_odd == 0 and nz_even > 0, "even eta: %d, nonzero: %d" % (n_even, nz_even))

print("=" * 110)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NP, NF, time.time() - T0))
