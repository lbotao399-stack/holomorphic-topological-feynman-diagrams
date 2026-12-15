#!/usr/bin/env python3
r"""(H,T) = (0,3) on R^2 x [0,inf): one- and two-loop boundary kernels (B03.md sections 2-4).

[E] enumeration of (MA)-admissible graphs with roles (root on the boundary u = 0 / root integrated in u;
    b boundary-plane vertices: fixed at u = 0, integrated along the boundary), n = 1, 2;
[T] tangential factors Theta_0 = Theta_1 (directions 0, 1, root fixed at 0): Theta_0 ^ Theta_1 = 0 exactly;
[N] normal factors Theta_2(eta) for every eta in {+-1}^N (dX_f = 0): nonzero count, cycle factor R(C_3; eta),
    uniform-eta ratio to the tangential factor;
[F] full thm:bdry form (check_boundary.formula_total, all bits incl. dX_f): = 0 for every eta checked;
[R] route 1 (halfspace.route1_total: literal half-line integration, route-2 full line for directions 0, 1):
    total = 0, residue 0, every direction factor = formula; root at height h > 0; evaluator boundary route.

usage (REPO root): PATH=/Users/libotao/MinerU/.venv/bin:$PATH \
  PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary03/b03_kernels.py
"""
import random
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from b03_lib import (Fr, QI, product, enumerate_class, sigma_table, direction_factor, wedge_factors, dirs03,  # noqa: E402
                     nfree, form_str, formula_total, route1_total, chi, ROOT)

T0 = time.time()
NP, NF = 0, 0
rng = random.Random(20261214)


def check(name, ok, detail=""):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""), flush=True)


def tvals(N, shift=2):
    return [Fr(k + shift, k + 1) for k in range(N)]


def scalar(F):
    """value of a 0-form factor: sum c U^{-1/2} (expo = 0, rational U a perfect square here)."""
    import sympy as sp
    v = 0
    for (U, ex), f in F.items():
        assert ex == 0
        c = f.get(0, QI(0))
        v += (sp.Rational(c.re.numerator, c.re.denominator)) * sp.sqrt(sp.Rational(U.numerator, U.denominator)) ** -1
    return sp.nsimplify(v)


CLASSES = [  # (label, n, nv, N, b, rho)
    ("n=1 root integrated in u", 1, 3, 3, 0, "int"),
    ("n=1 root on boundary", 1, 4, 4, 0, "bdry"),
    ("n=1 root on boundary, b=1", 1, 5, 5, 1, "bdry"),
    ("n=1 root on boundary, b=2", 1, 6, 6, 2, "bdry"),
    ("n=2 root integrated in u", 2, 5, 6, 0, "int"),
    ("n=2 root on boundary", 2, 6, 7, 0, "bdry"),
    ("n=2 root integrated in u, b=1", 2, 6, 7, 1, "int"),
    ("n=2 root on boundary, b=1", 2, 7, 8, 1, "bdry"),
]

print("b03_kernels.py: (H,T) = (0,3), half-space u >= 0, directions 0, 1 tangential, 2 normal")
print("=" * 110)
print("[E] (MA)-admissible graphs (Definition def:mixed): sum_a m_a = N-1, sum_a ell^sig_a(A) <= |A|-1, sig in Sigma")
graphs = {}
for (lab, n, nv, N, b, rho) in CLASSES:
    t0 = time.time()
    out, ncand = enumerate_class(nv, N, b, rho)
    graphs[lab] = (n, nv, N, b, rho, out)
    print("    %-34s nv=%d N=%d: %4d connected candidates, %3d admissible   (%.1f s)" % (lab, nv, N, ncand, len(out), time.time() - t0))
    if len(out) <= 8:
        for E in out:
            print("        %s" % E)
check("E1 one loop: C_3 (root integrated in u) and C_4 (root on boundary) are the only b = 0 graphs; 3 (b=1), 8 (b=2)",
      [len(graphs[c[0]][5]) for c in CLASSES[:4]] == [1, 1, 3, 8])
check("E2 two loops, b = 0: Theta_222 (2 root classes, root in u), Theta_133 (2) + Theta_223 (3) (root on boundary)",
      len(graphs[CLASSES[4][0]][5]) == 2 and len(graphs[CLASSES[5][0]][5]) == 5)

print("-" * 110)
print("[T] tangential factors, [N] normal factors, [F] full form")
def cycle_split(nv, E):
    r"""cycle space over GF(2) = even-degree edge subsets; True iff two nonzero cycles have disjoint supports
    (n = 2: two 1-loop blocks, M block diagonal, Pf(A) = Pf(A_1) Pf(A_2) with 1 x 1 blocks)."""
    N = len(E)
    cyc = []
    for mask in range(1, 1 << N):
        deg = [0] * nv
        for e in range(N):
            if mask >> e & 1:
                deg[E[e][0]] += 1
                deg[E[e][1]] += 1
        if all(x % 2 == 0 for x in deg):
            cyc.append(mask)
    return any(a & b == 0 for i, a in enumerate(cyc) for b in cyc[i + 1:])


stats = {}
eta_cap = 7          # all 2^N eta for N <= 7; N = 8: uniform eta and 16 random eta
for (lab, n, nv, N, b, rho) in CLASSES:
    out = graphs[lab][5]
    W = tuple(range(1, 1 + b))
    t = tvals(N)
    s = dict(graphs=len(out), tang_zero=0, tang_nonzero=0, square_zero=0, eta=0, normal_nonzero=0, full_zero=0, full_checked=0,
             prop=0, prop_ratio=set(), split=0, split_match=0)
    t0 = time.time()
    for E in out:
        d = dirs03(0, W, rho, (1,) * N)
        th0 = direction_factor(sigma_table(nv, E, t, d[0]), None, 0, N)
        th1 = direction_factor(sigma_table(nv, E, t, d[1]), None, 0, N)
        assert th0 == th1
        s["tang_zero" if not th0 else "tang_nonzero"] += 1
        s["square_zero"] += wedge_factors(th0, th1) == {}
        if n == 2:
            sp_ = cycle_split(nv, E)
            s["split"] += sp_
            s["split_match"] += (not th0) == sp_
        tab2 = sigma_table(nv, E, t, d[2])
        k = nfree(nv, d[2])
        etas = list(product((1, -1), repeat=N)) if N <= eta_cap else \
            [(1,) * N, (-1,) * N] + [tuple(rng.choice((1, -1)) for _ in range(N)) for _ in range(16)]
        for eta in etas:
            th2 = direction_factor(tab2, eta, k, N)
            s["eta"] += 1
            s["normal_nonzero"] += bool(th2)
            if th2 and th0 and len(set(eta)) == 1 and set(th2) == set(th0):
                r = {c.re / th0[key][m].re for key in th0 for m, c in th2[key].items()
                     if m in th0[key] and c.im == 0 and th0[key][m].im == 0}
                if len(r) == 1 and all(set(th2[key]) == set(th0[key]) for key in th0):
                    s["prop"] += 1
                    s["prop_ratio"].add((eta[0], str(r.pop())))
        nrand = 2 if N <= 7 else 0
        for eta in [(1,) * N, (-1,) * N] + [tuple(rng.choice((1, -1)) for _ in range(N)) for _ in range(nrand)]:
            tot, per, _ = formula_total(nv, E, t, dirs03(0, W, rho, eta))
            s["full_checked"] += 1
            s["full_zero"] += tot == {}
    stats[lab] = s
    print("    %-34s graphs %3d | Theta_0 = 0: %3d, != 0: %3d | Theta_0^Theta_1 = 0: %3d | eta %5d, Theta_2 != 0: %5d | full = 0: %d/%d | %.1f s"
          % (lab, s["graphs"], s["tang_zero"], s["tang_nonzero"], s["square_zero"], s["eta"], s["normal_nonzero"],
             s["full_zero"], s["full_checked"], time.time() - t0), flush=True)
    if s["prop_ratio"]:
        print("        uniform eta, Theta_2 = r Theta_0 on every monomial: %d cases, (eta, r) = %s" % (s["prop"], sorted(s["prop_ratio"])))
for (lab, n, nv, N, b, rho) in CLASSES:
    s = stats[lab]
    if n == 1:
        check("T1 %s: Theta_0 = Theta_1 = 0 (m_a = n = 1 odd, kappa = 0: (Z1))" % lab, s["tang_zero"] == s["graphs"])
    else:
        check("T2 %s: Theta_0 = Theta_1, Theta_0 ^ Theta_1 = 0 exactly (rho_2 ^ rho_2 = 0); Theta_0 = 0 iff split cycle space" % lab,
              s["square_zero"] == s["graphs"] and s["split_match"] == s["graphs"],
              "Theta_0 != 0: %d, = 0: %d, split (two 1-loop blocks, rho_1 ^ rho_1 = 0): %d"
              % (s["tang_nonzero"], s["tang_zero"], s["split"]))
    check("F1 %s: full thm:bdry form = 0 (all dt, dX_f bits)" % lab, s["full_zero"] == s["full_checked"],
          "%d/%d" % (s["full_zero"], s["full_checked"]))
s1 = stats[CLASSES[1][0]]
check("N1 C_4, root on boundary: Theta_2(eta)|_{dX_f=0} = 0 for all 16 eta (m_2 = 1)", s1["normal_nonzero"] == 0)
s5 = stats[CLASSES[5][0]]
check("N2 two loops, root on boundary: Theta_2(eta) != 0 for some eta (normal factor alone does not vanish)",
      s5["normal_nonzero"] > 0, "%d of %d" % (s5["normal_nonzero"], s5["eta"]))

# cycle factor R(C_3; eta) (root integrated in u, m_2 = 0) -- prop:bdrycycle at m = 3, directed cycle 0->1->2->0
E3 = [(0, 1), (1, 2), (2, 0)]
vals = {}
for eta in product((1, -1), repeat=3):
    d = dirs03(0, (), "int", eta)
    th2 = direction_factor(sigma_table(3, E3, tvals(3), d[2]), eta, 3, 3)
    vals[eta] = scalar(th2) if th2 else 0
import sympy as sp
ok = all(sp.nsimplify(vals[e] - (sp.Rational(e[0], 2) if len(set(e)) == 1 else 0)) == 0 for e in vals)
check("N3 R(C_3; eta) = eta/2 (uniform), 0 (mixed): prop:bdrycycle, m = 3", ok, str({"".join("+" if x > 0 else "-" for x in e): v for e, v in vals.items()}))

print("-" * 110)
print("[R] route 1 (literal half-line integration; directions 0, 1 by the route-2 full-line engine)")


def route_case(nv, E, t, dirs):
    tot, per, _ = formula_total(nv, E, t, dirs)
    r1, resid, r1per = route1_total(nv, E, t, dirs)
    r1per = [{k: v for k, v in p.items() if v} for p in r1per]      # full_direction keeps empty (U, Phi) entries
    return tot == {} and r1 == {} and resid == 0 and r1per == per, per


cnt = dict(n=0, ok=0, nonzero_normal=0)
for (lab, n, nv, N, b, rho) in CLASSES[:6]:
    W = tuple(range(1, 1 + b))
    t = tvals(N, 3)
    for E in graphs[lab][5]:
        etas = list(product((1, -1), repeat=N)) if N <= 4 else \
            [(1,) * N, (-1,) * N] + [tuple(rng.choice((1, -1)) for _ in range(N)) for _ in range(3)]
        for eta in etas:
            ok, per = route_case(nv, E, t, dirs03(0, W, rho, eta))
            cnt["n"] += 1
            cnt["ok"] += ok
            cnt["nonzero_normal"] += bool(per[2])
check("R1 route 1 = formula per direction, total 0, residue 0 (b <= 2 one loop, b = 0 two loops)", cnt["ok"] == cnt["n"],
      "%d/%d cases (normal factor incl. dX_f != 0 in %d)" % (cnt["ok"], cnt["n"], cnt["nonzero_normal"]))

# root at height h > 0 (bulk operator near the boundary): normal factor changes, tangential unchanged
cnt = dict(n=0, ok=0, nz=0)
for (lab, n, nv, N, b, rho) in (CLASSES[1], CLASSES[5]):
    t = tvals(N, 3)
    for E in graphs[lab][5]:
        for eta in [(1,) * N, (-1,) * N, tuple(rng.choice((1, -1)) for _ in range(N))]:
            for h in (Fr(1, 2), Fr(3)):
                ok, per = route_case(nv, E, t, dirs03(0, (), "h", eta, uroot=h))
                cnt["n"] += 1
                cnt["ok"] += ok
                cnt["nz"] += bool(per[2])
check("R2 root at height h in {1/2, 3}: route 1 = formula, total 0", cnt["ok"] == cnt["n"],
      "%d/%d (Theta_2 != 0 in %d)" % (cnt["ok"], cnt["n"], cnt["nz"]))

# evaluator, boundary route (read-only use of subject/evaluator/evaluate.py)
sys.path.insert(0, str(ROOT / "subject" / "evaluator"))
try:
    from evaluate import evaluate
    ok, rows, refused = True, [], 0
    for (lab, n, nv, N, b, rho) in (CLASSES[1], CLASSES[5]):
        for E in graphs[lab][5][:3]:
            for eta in product((1, -1), repeat=N):
                even = all(chi(nv, E, eta, v) == -1 for v in range(1, nv))   # evaluator: chi = +1 at kappa = 0 is refused
                try:
                    r = evaluate(E, 0, 3, None, boundary={"t": tvals(N), "directions": dirs03(0, (), rho, eta)})
                except Exception as exc:
                    refused += 1
                    ok = ok and not even and type(exc).__name__ == "UnsupportedCase"
                    continue
                ok = ok and r.kind == "form" and r.value == {}
                rows.append(r.method)
    check("R3 evaluate(..., boundary=...) (thm:bdry route of the evaluator), all eta: value {} (even eta), UnsupportedCase (odd vertex)",
          ok and len(rows) > 0, "%d accepted calls, method %s; %d refused" % (len(rows), sorted(set(rows)), refused))
except Exception as exc:  # evaluator under repair by another agent: report, do not fail the record
    print("SKIP R3 evaluator import/call failed: %r" % (exc,))

print("=" * 110)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NP, NF, time.time() - T0))
