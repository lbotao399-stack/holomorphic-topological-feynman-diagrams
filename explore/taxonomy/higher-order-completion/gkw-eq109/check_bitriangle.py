"""Independent exact recomputation of GKW (arXiv:2403.13049v1) Schwinger forms.

No python-flint, no repository imports.  sympy only.

Conventions (GKW HTML eqs. 48, 49, 59, 60):
  dVol = dx^C/(2 pi i);  orientation:  int pi^{-T/2} e^{-u.u - x xbar} dVol dxbar du = +1;
  I = int [prod_{v != v*} dVol_v e^{lambda_v x_v}] [prod_e P(x_{e0}-x_{e1}; t_e)],
  P(x;t) = pi^{-T/2} e^{-s^2 - x y} dy ds,  y = xbar/t,  s = u/sqrt(t).
Spatial block of vertex v (first in the wedge): dVol_v, dxbar_v, du_v (per direction).
Holomorphic integral:  int dVol dxbar e^{x(lambda - a xbar)} g(xbar) = g(lambda/a)/a.
Real integral:  int d^n u e^{-u^T L u} g = pi^{n/2} det(L)^{-1/2} E[g],  Cov = L^{-1}/2.
Projective orientation:  iota_E(dt_0 ... dt_{E-1}) positive.
"""
import sys
from itertools import combinations
import sympy as sp

PI = sp.pi


# ---------------------------------------------------------------- exterior algebra
def wedge(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if ma & mb:
                continue
            inv = sum(bin(mb & ((1 << i) - 1)).count("1")
                      for i in range(ma.bit_length()) if ma >> i & 1)
            k = ma | mb
            out[k] = out.get(k, 0) + (-1) ** inv * ca * cb
    return {k: v for k, v in out.items() if v != 0}


def gaussian_expect(poly, us, cov):
    """E[poly(us)] for centered Gaussian with covariance cov (Isserlis)."""
    poly = sp.Poly(sp.expand(poly), *us) if us else None
    if poly is None:
        return poly
    J = sp.symbols("J0:%d" % len(us))
    gen = sp.exp(sum(J[i] * cov[i, j] * J[j] for i in range(len(us))
                     for j in range(len(us))) / 2)
    total = 0
    cache = {}
    for mon, c in poly.terms():
        if sum(mon) % 2:
            continue
        if mon not in cache:
            d = gen
            for i, k in enumerate(mon):
                if k:
                    d = sp.diff(d, J[i], k)
            cache[mon] = sp.simplify(d.subs({j: 0 for j in J}))
        total += c * cache[mon]
    return total


# ---------------------------------------------------------------- Schwinger form
def schwinger_form(nv, root_free, edges, dirs, edge_dirs=None, lam=None, tvals=None):
    """
    nv: number of vertices 0..nv-1.  root_free[v]: tuple of directions free at v
    (empty for the fixed vertex v*).  dirs: list of 'H'/'T'.  edges: (tail, head).
    edge_dirs[e]: directions carried by edge e (default: all).
    Returns (t symbols, dict dt-mask -> coefficient), dt-mask over edges.
    """
    E = len(edges)
    t = sp.symbols("t0:%d" % E, positive=True) if tvals is None else [sp.Rational(x) for x in tvals]
    if edge_dirs is None:
        edge_dirs = [tuple(range(len(dirs)))] * E
    # basis
    basis = []
    for v in range(nv):
        for d in root_free[v]:
            if dirs[d] == "H":
                basis.append(("dVol", v, d))
        for d in root_free[v]:
            if dirs[d] == "H":
                basis.append(("dxb", v, d))
        for d in root_free[v]:
            if dirs[d] == "T":
                basis.append(("du", v, d))
    nspace = len(basis)
    basis += [("dt", e) for e in range(E)]
    idx = {b: i for i, b in enumerate(basis)}
    coord = {}
    for v in range(nv):
        for d in root_free[v]:
            nm = ("xb" if dirs[d] == "H" else "u") + "%d_%d" % (v, d)
            coord[(v, d)] = sp.Symbol(nm, real=True)

    def X(v, d):
        return coord.get((v, d), 0)

    def dX(v, d):
        kind = "dxb" if dirs[d] == "H" else "du"
        return {1 << idx[(kind, v, d)]: 1} if (v, d) in coord else {}

    def add(f, g, s=1):
        out = dict(f)
        for k, c in g.items():
            out[k] = out.get(k, 0) + s * c
        return {k: c for k, c in out.items() if c != 0}

    form = {0: sp.Integer(1)}
    for v in range(nv):
        for d in root_free[v]:
            if dirs[d] == "H":
                form = wedge(form, {1 << idx[("dVol", v, d)]: 1})
    pref = sp.Integer(1)
    for e, (a, b) in enumerate(edges):
        te = t[e]
        hol = [d for d in edge_dirs[e] if dirs[d] == "H"]
        top = [d for d in edge_dirs[e] if dirs[d] == "T"]
        for d in hol:
            xe = X(a, d) - X(b, d)
            dxe = add(dX(a, d), dX(b, d), -1)
            dy = {k: c / te for k, c in dxe.items()}
            dy = add(dy, {1 << idx[("dt", e)]: -xe / te**2})
            form = wedge(form, dy)
        for d in top:
            ue = X(a, d) - X(b, d)
            due = add(dX(a, d), dX(b, d), -1)
            ds = {k: c / sp.sqrt(te) for k, c in due.items()}
            ds = add(ds, {1 << idx[("dt", e)]: -ue / (2 * te**sp.Rational(3, 2))})
            form = wedge(form, ds)
            pref *= PI ** sp.Rational(-1, 2)
    full = (1 << nspace) - 1
    # integrate direction by direction
    subs_mean = {}
    gauss_pref = sp.Integer(1)
    real_vars, real_cov_blocks = [], []
    for d, kind in enumerate(dirs):
        free = [v for v in range(nv) if (v, d) in coord]
        n = len(free)
        L = sp.zeros(n, n)
        for e, (a, b) in enumerate(edges):
            if d not in edge_dirs[e]:
                continue
            for p in (a, b):
                for q in (a, b):
                    if p in free and q in free:
                        L[free.index(p), free.index(q)] += (1 if p == q else -1) / t[e]
        if kind == "H":
            lamvec = sp.Matrix([lam[v] for v in free])
            mean = L.LUsolve(lamvec)
            for i, v in enumerate(free):
                subs_mean[coord[(v, d)]] = sp.simplify(mean[i])
            gauss_pref *= 1 / L.det()
        else:
            gauss_pref *= PI ** sp.Rational(n, 2) / sp.sqrt(L.det())
            real_vars += [coord[(v, d)] for v in free]
            real_cov_blocks.append(L.inv() / 2)
    cov = sp.diag(*real_cov_blocks) if real_cov_blocks else sp.zeros(0, 0)
    out = {}
    for mask, c in form.items():
        if mask & full != full:
            continue
        c = sp.expand(c.subs(subs_mean))
        c = gaussian_expect(c, real_vars, cov) if real_vars else c
        val = sp.simplify(pref * gauss_pref * c)
        if val != 0:
            out[mask >> nspace] = val
    return t, out


def iota_E_coeff(t, form):
    """form = c * iota_E(dt_0...dt_{E-1}); return c (checked on every component)."""
    E = len(t)
    cs = []
    for k in range(E):
        mask = ((1 << E) - 1) ^ (1 << k)
        cs.append(sp.simplify(form.get(mask, 0) / ((-1) ** k * t[k])))
    for c in cs[1:]:
        assert sp.simplify(c - cs[0]) == 0, (cs[0], c)
    return sp.factor(cs[0])


def form_from_terms(terms, t):
    """terms: list of (coef, [edge indices]) meaning coef * dt_i dt_j ... in that order."""
    out = {}
    for coef, es in terms:
        f = {0: sp.Integer(1)}
        for e in es:
            f = wedge(f, {1 << e: 1})
        for k, c in f.items():
            out[k] = out.get(k, 0) + coef * c
    return {k: sp.simplify(c) for k, c in out.items() if sp.simplify(c) != 0}


def ratio(f, g):
    keys = set(f) | set(g)
    rs = set()
    for k in keys:
        a, b = f.get(k, 0), g.get(k, 0)
        assert b != 0, ("support", k)
        rs.add(sp.simplify(sp.radsimp(a / b)))
    return rs


LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def main():
    l1, l2, l3 = sp.symbols("lambda1 lambda2 lambda3")
    lam = sp.Symbol("lambda")

    # ---------------- calibration 1: H=0,T=1 banana (GKW sec:exampleH0T1: I_N=2^{1-N}, P=sign/2)
    import mpmath as mp
    mp.mp.dps = 30
    for N in (1, 3):
        t, f = schwinger_form(2, [(), (0,)], [(1, 0)] * N, ["T"])
        if N == 1:
            val = f[0]
            say("banana (H,T)=(0,1) N=1: 0-form =", val, "  GKW I_1 (sec:exampleH0T1): 1")
            assert val == 1
            continue
        c = iota_E_coeff(t, f)
        say("banana (H,T)=(0,1) N=%d: omega = c*iota_E, c =" % N, c)
        g = sp.lambdify(t[:-1], c.subs(t[-1], 1), "mpmath")
        val = mp.quad(lambda a, b: g(a, b), [0, 1, mp.inf], [0, 1, mp.inf])
        say("  integral over RP^2_> with iota_E orientation (float, 30 digits) =", mp.nstr(val, 20),
            "  GKW I_3=2^{1-3} (sec:exampleH0T1): 1/4")
        assert abs(val - mp.mpf(1) / 4) < mp.mpf(10) ** -15

    # ---------------- calibration 2: H=1,T=0 banana (GKW eq:INH1T0: residue, P=1/w)
    for N in (1, 2, 3):
        t, f = schwinger_form(2, [(), (0,)], [(1, 0)] * N, ["H"], lam=[0, lam])
        if N == 1:
            val = f[0]
        else:
            c = iota_E_coeff(t, f)
            val = c.subs(t[-1], 1)
            for i in range(N - 1):
                val = sp.integrate(val, (t[i], 0, sp.oo))
            val = sp.simplify(val)
        # GKW eq:INH1T0 with edge (w_1 - w_0), vertex 1 free at w, vertex 0 at origin
        w = sp.Symbol("w")
        ref = sp.residue(sp.exp(lam * w) / w ** N, w, 0)
        say("banana (H,T)=(1,0) N=%d: integral over RP^%d_> with iota_E orientation =" % (N, N - 1), val,
            "  GKW eq:INH1T0 residue:", ref, "  ratio:", sp.simplify(val / ref))
        assert sp.simplify(val - (-1) ** (N - 1) * ref) == 0

    # ---------------- single edge: Appendix B  P_eps = int_eps^oo (dt-component of calP) dt
    u, x, xb, tt = sp.symbols("u x xbar t", positive=True)
    B_T = -u / (2 * tt ** sp.Rational(3, 2)) * sp.exp(-u ** 2 / tt) / sp.sqrt(PI)
    B_H = -xb / tt ** 2 * sp.exp(-x * xb / tt)
    say("calP = dt B + K;  int_0^oo B dt:  T: ", sp.simplify(sp.integrate(B_T, (tt, 0, sp.oo))),
        "(u>0; GKW sec:exampleH0T1 P=+sign(u)/2)   H: ",
        sp.simplify(sp.integrate(B_H, (tt, 0, sp.oo))), "(GKW eq:INH1T0 P=+1/x)")

    # ---------------- printed defect forms (orientation-free form comparison)
    # Gamma_A: H=0,T=2; v1 bulk (par,perp), v2,v3 on defect (par), v0 fixed; edges 12,13,10.
    t, f = schwinger_form(4, [(), (0, 1), (0,), (0,)], [(1, 2), (1, 3), (1, 0)], ["T", "T"])
    U3 = t[0] * t[1] + t[0] * t[2] + t[1] * t[2]
    P = t[0] * t[1] * t[2]
    pr = form_from_terms([(-1 / (t[0] * t[1]), [0, 1]), (1 / (t[0] * t[2]), [0, 2]),
                          (-1 / (t[1] * t[2]), [1, 2])], t)
    printed = {k: -P / (8 * PI * U3 ** sp.Rational(3, 2)) * c for k, c in pr.items()}
    say("Gamma_A (H,T)=(0,2): direct/printed =", ratio(f, printed))
    # Gamma_C: H=T=1; v1 bulk (C and R), v2,v3 defect (R only), v0 fixed; edges 12,13,10.
    t, f = schwinger_form(4, [(), (0, 1), (1,), (1,)], [(1, 2), (1, 3), (1, 0)], ["H", "T"],
                          lam=[0, lam, 0, 0])
    printed = {k: lam ** 2 * (-(P ** 2) / U3 ** 3) * c for k, c in pr.items()}
    say("Gamma_C (H,T)=(1,1), dVol=dx/(2 pi i): direct/printed =", ratio(f, printed))

    # ---------------- bitriangle, GKW labels: vertices 1,2,3 free, 4 = v*;
    # edges in order 12,23,24,31,43  (code vertices 0,1,2,3 = GKW 1,2,3,4).
    edges = [(0, 1), (1, 2), (1, 3), (2, 0), (3, 2)]
    t12, t23, t24, t31, t43 = sp.symbols("t0:5", positive=True)
    U = (t12 * t23 + t12 * t24 + t23 * t24 + t23 * t31 + t24 * t31 + t12 * t43
         + t23 * t43 + t31 * t43)
    Pt = t12 * t23 * t24 * t31 * t43
    # alpha (H,T)=(0,1)
    t, alpha = schwinger_form(4, [(0,), (0,), (0,), ()], edges, ["T"])
    a_pr = form_from_terms([
        (t24 + t43, [0, 1]), (t24 + t43, [3, 1]),
        (t12 + t31, [1, 2]), (t12 + t31, [1, 4]),
        (-t23, [0, 2]), (-t23, [0, 4]), (-t23, [3, 2]), (-t23, [3, 4])], t)
    a_pr = {k: c / (8 * PI * U ** sp.Rational(3, 2)) for k, c in a_pr.items()}
    say("bitriangle alpha (H,T)=(0,1): direct/printed(GKW alpha_bitriangle, HTML eq.106) =", ratio(alpha, a_pr))
    a2 = wedge(alpha, alpha)
    say("alpha^2 =", {k: sp.simplify(c) for k, c in a2.items() if sp.simplify(c) != 0})
    # rho (H,T)=(1,0)
    t, rho = schwinger_form(4, [(0,), (0,), (0,), ()], edges, ["H"], lam=[l1, l2, l3, 0])
    say("bitriangle rho (H,T)=(1,0) components (no pi):",
        sorted((bin(k), sp.factor(c)) for k, c in rho.items()))
    # omega (H,T)=(1,1): exact at rational points (symbolic lambda), all components
    def bit(tv):
        T12, T23, T24, T31, T43 = [sp.Rational(x) for x in tv]
        Uv = (T12 * T23 + T12 * T24 + T23 * T24 + T23 * T31 + T24 * T31 + T12 * T43
              + T23 * T43 + T31 * T43)
        Pv = T12 * T23 * T24 * T31 * T43
        tt, om = schwinger_form(4, [(0, 1), (0, 1), (0, 1), ()], edges, ["H", "T"],
                                lam=[l1, l2, l3, 0], tvals=tv)
        _, al = schwinger_form(4, [(0,), (0,), (0,), ()], edges, ["T"], tvals=tv)
        _, rh = schwinger_form(4, [(0,), (0,), (0,), ()], edges, ["H"], lam=[l1, l2, l3, 0], tvals=tv)
        c_om = iota_E_coeff(tt, om)
        ref = -l1 * (l1 + l2 + l3) / (8 * PI * Uv ** sp.Rational(5, 2))
        dv = form_from_terms([
            (-1 / (T12 * T23 * T24 * T31), [0, 1, 2, 3]),
            (1 / (T12 * T23 * T24 * T43), [0, 1, 2, 4]),
            (-1 / (T12 * T23 * T31 * T43), [0, 1, 3, 4]),
            (1 / (T12 * T24 * T31 * T43), [0, 2, 3, 4]),
            (-1 / (T23 * T24 * T31 * T43), [1, 2, 3, 4])], tt)
        om_pr = {k: -PI ** 2 / 4 * Uv ** sp.Rational(-5, 2) * Pv * l1 * (l1 + l2 + l3) * c
                 for k, c in dv.items()}
        K = l1 * (l1 + l2 + l3) / (2 * Uv ** sp.Rational(5, 2))
        return dict(c_om=c_om, cU=sp.factor(sp.simplify(c_om * Uv ** sp.Rational(5, 2))), ref_ok=sp.simplify(c_om - ref) == 0,
                    dvol=sp.simplify(iota_E_coeff(tt, dv) * Pv),
                    om_over_ar=ratio(om, wedge(al, rh)),
                    pr_over_dir=ratio(om_pr, om),
                    pr_c=sp.factor(iota_E_coeff(tt, om_pr) * Uv ** sp.Rational(5, 2)),
                    dir_over_K=sp.simplify(c_om / K), pr_over_K=sp.simplify(iota_E_coeff(tt, om_pr) / K))
    pts = [(1, 1, 1, 1, 1), (2, 3, 5, 7, 11), (sp.Rational(1, 3), 4, sp.Rational(5, 2), 1, 7),
           (13, sp.Rational(1, 2), 3, sp.Rational(9, 4), 6)]
    for tv in pts:
        r = bit(tv)
        say("bitriangle (H,T)=(1,1) at t=(t12,t23,t24,t31,t43)=%s:" % (tuple(str(x) for x in tv),))
        say("  direct omega = c*iota_E, c*U^{5/2} =", r["cU"], "; equals -l1(l1+l2+l3)/(8 pi U^{5/2}):", r["ref_ok"])
        assert r["ref_ok"]
        say("  GKW dVol_t * prod t = c*iota_E, c =", r["dvol"])
        say("  direct omega/(alpha wedge rho) =", r["om_over_ar"])
        say("  printed eq.109 omega = c*iota_E, c*U^{5/2} =", r["pr_c"])
        say("  printed(eq.109)/direct =", r["pr_over_dir"])
        say("  direct/K_htk =", r["dir_over_K"], "   printed/K_htk =", r["pr_over_K"])
        assert r["pr_over_dir"] == {-2 * PI ** 3} and r["dir_over_K"] == -1 / (4 * PI)

    # ---------------- rescaling test
    # per-holomorphic-vertex measure factor c_H, per (edge, real direction) factor c_T:
    # alpha_bitriangle ~ c_T^5, Gamma_C ~ c_H c_T^3, omega_bitriangle ~ c_H^3 c_T^5.
    say("rescaling: |alpha ratio|=1 => c_T^5=1 => c_T=1 (real); |Gamma_C ratio|=1 => |c_H|=1;"
        " then |c_H^3 c_T^5| = 1 != 2 pi^3 = |printed(eq.109)/direct|")


if __name__ == "__main__":
    main()
