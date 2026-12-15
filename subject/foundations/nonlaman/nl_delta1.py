r"""Task 3(b),(c), 4: (1,1), k = 2, delta = 1 (and the delta = 1 Schwinger side).

Conventions (nl_ht_graphs): a = 0 at x = (z, zb, u), root r = nv-1 at 0, internal vertices v carry e^{l_v z_v};
c_real = 1/2; measure d^2z du / pi^{3/2}; d = dbar + d_u (z holomorphic parameter); R = (z zb + u^2)^{1/2}.
P = (sqrt(pi)/4) (u dzb - 2 zb du) / R^3   (edge amplitude, A_edge = P).
A_Gamma(x) = int_{R^N_{>0}} [Omega^pos]_{dt_0..dt_{N-1}} = sum_j A^{(j)},  A^{(j)} of degree j in l,
    A^{(j)} = sum_terms l-mon z^cz zb^a u^b Gamma(p) R^{-2p} I,   I = int c(t) S(t)^{-p} delta(1 - sum_{i in sec} t_i) d^N t,
p = a + b/2 (nl_ht_int); I exact on a Cheng-Wu section (SECTIONS), cross-checked numerically (exp-sinh rule) on the section t_{N-1} = 1.
Weight under x -> rho x, l -> l/rho: A^{(j)} has weight j - V_int; weight 0 <=> j = V_int = n + 1.
Projective integrals: int_{RP^{N-1}_{>0}} g Omega_0 := int g delta(1 - sum t) d^N t,  Omega_0 = sum_i (-1)^i t_i dt^{(i)}.
"""
import os
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "code"))
from nl_ht_graphs import build, GRAPHS, z, zb, u  # noqa: E402
from nl_ht_int import position_terms, s2_moment  # noqa: E402

LOG = []
R = sp.sqrt(z * zb + u ** 2)
SQPI = sp.sqrt(sp.pi)
P = (SQPI / 4 * u / R ** 3, -SQPI / 2 * zb / R ** 3)
la = sp.Symbol("la")
Rs = sp.Symbol("Rs", positive=True)    # placeholder for R in amplitude output
l1, l2 = sp.symbols("l1 l2")
s_, v_, T_ = sp.symbols("s v T", positive=True)


def out(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def is0(e):
    return sp.simplify(sp.expand(e)) == 0


def dfun(f):
    return (sp.diff(f, zb), sp.diff(f, u))


def series_l(expr, lvars, j):
    """degree-j part in lvars of expr (expanded in powers via scaling e)."""
    e = sp.Symbol("eps")
    ser = sp.series(expr.subs({x: e * x for x in lvars}), e, 0, j + 1).removeO()
    return sp.expand(ser.coeff(e, j))


def Apath(l):
    return -(SQPI / 2) * (u / R) * (sp.exp(l * z) - 1) / z


def sections(name, t):
    """Cheng-Wu sections with positive parametrisations; returns (substitution, Jacobian, integration order)."""
    y = sp.Symbol("y", positive=True)
    if name == "path":       # delta(1 - t0 - t1)
        return {t[0]: 1 - s_, t[1]: s_}, sp.Integer(1), [(s_, 0, 1)]
    if name == "paw_t1p":    # delta(1 - t0 - t1 - t2),  t3 = s(1-s) y
        return ({t[1]: s_, t[0]: (1 - s_) * (1 - v_), t[2]: (1 - s_) * v_, t[3]: s_ * (1 - s_) * y},
                (1 - s_) * s_ * (1 - s_), [(y, 0, sp.oo), (v_, 0, 1), (s_, 0, 1)])
    if name == "triangle":   # delta(1 - t0 - t2), t1 = direct edge a-r
        return {t[0]: 1 - s_, t[2]: s_, t[1]: T_}, sp.Integer(1), [(T_, 0, sp.oo), (s_, 0, 1)]
    if name == "C4_opp":     # delta(1 - t0 - t1)
        return {t[0]: 1 - s_, t[1]: s_, t[2]: T_ * (1 - v_), t[3]: T_ * v_}, T_, [(T_, 0, sp.oo), (v_, 0, 1), (s_, 0, 1)]
    raise KeyError(name)


def exact_I(name, t, f):
    sub, jac, order = sections(name, t)
    g = sp.expand_power_base(sp.factor(f.subs(sub, simultaneous=True) * jac), force=True)
    g = sp.powsimp(g, force=True)
    for var, lo, hi in order:
        g = sp.integrate(sp.expand(g), (var, lo, hi), conds="none")
        g = sp.powsimp(sp.expand_power_base(sp.simplify(g), force=True), force=True)
    return sp.simplify(g)


def numeric_I(t, f, h=0.15, kmax=3.4):
    """Cheng-Wu section t_{N-1} = 1; exp-sinh rule t = e^{pi sinh k} on each remaining (0, inf); mpmath (no overflow)."""
    import itertools
    import mpmath as mp
    mp.mp.dps = 20
    N = len(t)
    g = f.subs(t[N - 1], 1)
    fn = sp.lambdify(t[:N - 1], g, "mpmath")
    ks = [i * h for i in range(-int(kmax / h), int(kmax / h) + 1)]
    nodes = [(mp.e ** (mp.pi * mp.sinh(k)), h * mp.pi * mp.cosh(k) * mp.e ** (mp.pi * mp.sinh(k))) for k in ks]
    tot = mp.mpf(0)
    for combo in itertools.product(nodes, repeat=N - 1):
        w = mp.mpf(1)
        for _, wi in combo:
            w *= wi
        tot += w * fn(*[x for x, _ in combo])
    return float(tot)


def amplitude(name, j, B=None, check=True):
    B = B or build(name, "both")
    t = B["t"]
    lamvars = list(B["lam"].values())
    terms, S = position_terms(B, [], 0, j, lamvars)
    A, worst, raw = sp.Integer(0), 0.0, []
    for lm, a, b, cz, coef in terms:
        p = sp.Integer(a) + sp.Rational(b, 2)
        f = coef * S ** (-p)
        Ie = exact_I(name, t, f)
        if check:
            In = numeric_I(t, f)
            err = abs(float(Ie) - In) / max(1e-300, abs(In)) if In != 0 else abs(float(Ie))
            worst = max(worst, err) if np.isfinite(err) else float('inf')
        raw.append((lm, a, b, cz, Ie))
        A += lm * z ** cz * zb ** a * u ** b * sp.gamma(p) * Rs ** (-2 * p) * Ie
    return sp.expand(A), worst, raw


def amplitude1(name, B, j):
    """1-form A^{(j)} = f_zb dzb + f_u du (coefficient of dt_0..dt_{N-1} ^ dX_a, t integrated first)."""
    N, t = B["N"], B["t"]
    lamvars = list(B["lam"].values())
    comps = []
    for bits, w in (([N], sp.Integer(1)), ([N + 1], sp.Rational(1, 2))):
        terms, S = position_terms(B, bits, w, j, lamvars)
        c = sp.Integer(0)
        for lm, a, b, cz, coef in terms:
            p = w + a + sp.Rational(b, 2)
            c += lm * z ** cz * zb ** a * u ** b * sp.gamma(p) * Rs ** (-2 * p) * exact_I(name, t, coef * S ** (-p))
        comps.append(sp.expand(c))
    return tuple(comps)


def solve_signs(lhs, faces, js, lvars):
    """all sigma in {+1,-1}^len(faces) with d A^{(j)} = sum sigma_f F_f^{(j)} for every j in js."""
    from itertools import product as iprod
    sols = []
    for sig in iprod((1, -1), repeat=len(faces)):
        ok = True
        for j in js:
            for i in range(2):
                rhs = sum(sg * series_l(F[i], lvars, j) for sg, F in zip(sig, faces))
                if not is0(lhs[j][i] - rhs):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            sols.append(sig)
    return sols


def pole(A, sgn):
    return sp.simplify(A.subs({z: 0, zb: 0, Rs: 1}).subs(u, sgn))


def s2_avg(Aser, n):
    """(1/4pi) int_{S^2} e^{la z} A dA, degree n+1 part; Aser[j] = A^{(j)} (in Rs)."""
    tot = sp.Integer(0)
    for j, Aj in Aser.items():
        k = n + 1 - j
        if k < 0 or Aj == 0:
            continue
        poly = sp.Poly(sp.expand(Aj.subs(Rs, 1)), z, zb, u)
        for (cz, a, b), c in poly.terms():
            tot += la ** k / sp.factorial(k) * c * s2_moment(cz + k, a, b)
    return sp.expand(tot / (4 * sp.pi))


def equator(Aser, n, u0=0):
    """oint_{u = u0, |z|^2 = 1 - u0^2} dz e^{la z} A (counterclockwise), degree-n part; zb = (1-u0^2)/z."""
    tot = sp.Integer(0)
    for j, Aj in Aser.items():
        k = n - j
        if k < 0:
            continue
        if Aj == 0:
            continue
        e = sp.expand(Aj.subs(Rs, 1).subs(u, u0))
        poly = sp.Poly(e, z, zb)
        for (cz, a), c in poly.terms():
            if cz + k - a == -1:
                tot += la ** k / sp.factorial(k) * c * (1 - u0 ** 2) ** a * 2 * sp.pi * sp.I
    return sp.expand(tot)


def proj_top(name, B, subs):
    """int_{RP^{N-1}} of the top (N-1) dt-component with no dX bits; g = c_i / ((-1)^i t_i), Cheng-Wu section."""
    N, t = B["N"], B["t"]
    gs = []
    for i in range(N):
        mask = ((1 << N) - 1) & ~(1 << i)
        c = B["form"].get(mask, 0)
        gs.append(sp.simplify((B["pref"] * c * sp.exp(B["expo"])).subs(subs) / ((-1) ** i * t[i])))
    for g in gs[1:]:
        assert is0(g - gs[0]), "not basic"
    if is0(gs[0]):
        return sp.Integer(0)
    return exact_I(name, t, gs[0])


def main():
    import htk
    t_start = time.time()
    out("# nl_delta1: (1,1), k = 2, delta = 1")
    # ---------------- vanishing graphs
    for name in ["C4_adj", "paw_cp", "paw_t1t2", "path2"]:
        B = build(name, "both")
        N = B["N"]
        top = B["form"].get((1 << N) - 1, 0)
        out("[vanish] %-9s delta=%d  [Omega^pos]_{dt^N} = 0 exactly: %s" %
            (name, 2 * B["nv"] - 3 - N, top == 0 or is0(top)))
    # ---------------- amplitudes
    data = {}
    for name, js in [("path", [0, 1, 2, 3, 4]), ("C4_opp", [0, 1, 2, 3]), ("paw_t1p", [0, 1, 2, 3])]:
        B = build(name, "both")
        nv, N = B["nv"], B["N"]
        n = N - nv + 1
        Aser = {}
        for j in js:
            t0 = time.time()
            Aj, w, raw = amplitude(name, j, B)
            Aser[j] = Aj
            out("[A] %-8s j=%d  A^(j) = %s   (exact vs exp-sinh rel.err %.1e, %.1fs)" % (name, j, Aj, w, time.time() - t0))
        data[name] = (B, n, Aser)
    # path closed form
    B, n, Aser = data["path"]
    ok = all(is0(Aser[j].subs(Rs, R) - series_l(Apath(l1), [l1], j)) for j in Aser)
    out("[path] A_path = -(sqrt(pi)/2)(u/R)(e^{l1 z}-1)/z : degrees 0..4 agree: %s" % ok)
    # triangle 1-form (delta = 0) = tau P A_path
    Bt = build("triangle", "both")
    taus = []
    for j in range(0, 4):
        At = amplitude1("triangle", Bt, j)
        tj = [tau for tau in (1, -1) if all(is0(At[i].subs(Rs, R) - tau * series_l(P[i] * Apath(l1), [l1], j)) for i in range(2))]
        taus.append(tj)
        out("[triangle] j=%d  A_tri^(j) = (%s) dzb + (%s) du ;  = tau P A_path^(j) for tau in %s" % (j, At[0], At[1], tj))
    tau = taus[1][0]
    Atri = lambda lam: tuple(tau * c * Apath(lam) for c in P)  # noqa: E731
    # faces: A_{Gamma/A} for A = {a,v} (factor e^{l_v z}) and A = {v,r}
    dpath = {j: dfun(series_l(Apath(l1), [l1], j)) for j in range(0, 5)}
    sp_path = solve_signs(dpath, [tuple(sp.exp(l1 * z) * c for c in P), P], range(0, 5), [l1])
    out("[faces] path   : d A = s1 e^{l1 z} A_edge[{a,1}] + s2 A_edge[{1,r}],  A_edge = P ; (s1,s2) solutions: %s" % sp_path)
    out("[faces] path   : closed form d A_path = (e^{l1 z} - 1) P (all orders): %s"
        % all(is0(dfun(Apath(l1))[i] - (sp.exp(l1 * z) - 1) * P[i]) for i in range(2)))
    B, n, Aser = data["C4_opp"]
    kap = [k for k in (1, -1) if all(is0(Aser[j].subs(Rs, R) - k * series_l(Apath(l1) * Apath(l2), [l1, l2], j)) for j in Aser)]
    out("[C4_opp] A = kappa A_path(l1) A_path(l2), degrees 0..3: kappa in %s" % kap)
    dC = {j: dfun(Aser[j].subs(Rs, R)) for j in Aser}
    fC = [tuple(sp.exp(l1 * z) * c for c in Atri(l2)), Atri(l2), tuple(sp.exp(l2 * z) * c for c in Atri(l1)), Atri(l1)]
    out("[faces] C4_opp : d A = s1 e^{l1 z} A_tri(l2)[{a,1}] + s2 A_tri(l2)[{1,r}] + s3 e^{l2 z} A_tri(l1)[{a,2}]"
        " + s4 A_tri(l1)[{2,r}] ; solutions (j<=3): %s" % solve_signs(dC, fC, sorted(Aser), [l1, l2]))
    B, n, Aser = data["paw_t1p"]
    dP = {j: dfun(Aser[j].subs(Rs, R)) for j in Aser}
    out("[faces] paw_t1p: d A = s1 A_tri(l1)[{2,r}]  (faces {a,1},{a,2},{1,2}: double edge, P^P = 0; {a,1,2}: K_triangle = 0)"
        " ; solutions (j<=3): %s" % solve_signs(dP, [Atri(l1)], sorted(Aser), [l1, l2]))
    out("[faces] paw_t1p: closedness d A = 0 (control): %s" % (solve_signs(dP, [], sorted(Aser), [l1, l2]) != []))
    # ---------------- S^2 average vs K^pos of Gamma + e_{ar}
    plus = {"path": "triangle", "C4_opp": "diamond_33", "paw_t1p": "diamond_32"}
    for name in ["path", "C4_opp", "paw_t1p"]:
        B, n, Aser = data[name]
        nv, edges = GRAPHS[name]
        G2 = htk.Graph(nv, list(edges) + [(0, nv - 1)])
        lams = [la] + [sp.Symbol("l%d" % v) for v in range(1, nv - 1)]
        K = sp.expand(htk.kernel_exact(G2, [[x] for x in lams], T=1) * sp.Rational(1, 2) ** (n + 1))
        avg = s2_avg(Aser, n)
        out("[avg] %-8s <e^{la z} A>_{S^2} = %s ;  K^pos(%s) = 2^{-(n+1)} K_htk = %s ; equal: %s ; flipped sign equal: %s"
            % (name, avg, plus[name], K, is0(avg - K), is0(avg + K) and not is0(K)))
    # ---------------- pole values, u-line kernel
    for name in ["path", "C4_opp", "paw_t1p"]:
        B, n, Aser = data[name]
        V_int = B["nv"] - 2
        Aw = Aser[V_int]
        AN, AS = pole(Aw, 1), pole(Aw, -1)
        Bu = build(name, "uline")
        Ku = proj_top(name, Bu, {z: 0, zb: 0})
        out("[pole] %-8s weight-0 (j=%d): A(N) = %s, A(S) = %s, A(N)-A(S) = %s ; K_uline = %s ; A(N)-A(S) = sqrt(pi) K_uline: %s"
            % (name, V_int, AN, AS, sp.simplify(AN - AS), Ku, is0(AN - AS - SQPI * Ku)))
    # ---------------- equator / latitude pairing, z-plane kernel, bulk Omega
    u0 = sp.Symbol("u0")
    for name in ["path", "C4_opp", "paw_t1p"]:
        B, n, Aser = data[name]
        E0 = equator(Aser, n, 0)
        Eu = sp.factor(equator(Aser, n, u0))
        Bz = build(name, "zplane")
        Kz = proj_top(name, Bz, {u: 0})
        Bb = build(name, "bulk")
        bulk_nonzero = [bin(k).count("1") for k, v in Bb["form"].items() if not is0(v)]
        bulk = {bin(k): sp.simplify(Bb["pref"] * v) for k, v in Bb["form"].items() if not is0(v)}
        ratio = sp.simplify(E0 / Kz) if Kz != 0 else None
        out("[eq] %-8s n=%d  E(u0) = %s ; E(0) = %s ; K_zplane(u=0) = %s ; E(0)/K_zplane = %s ; bulk Omega_Gamma = %s"
            % (name, n, Eu, E0, Kz, ratio, bulk if bulk else 0))
    # ---------------- controls: c = 1
    Bc = build("path", "both", c=sp.Integer(1))
    A1c, _, _ = amplitude("path", 1, Bc, check=False)
    dAc1 = dfun(A1c.subs(Rs, R))
    F1 = tuple(series_l((sp.exp(l1 * z) - 1) * P[i], [l1], 1) for i in range(2))
    out("[control c=1] path A^(1) = %s ; d A^(1) = face term: %s" % (A1c, all(is0(dAc1[i] - F1[i]) for i in range(2))))
    sols = solve_signs(dP, [Atri(l1)], sorted(Aser), [l1, l2])
    sgn_paw = sols[0][0] if sols else 1
    Bc = build("paw_t1p", "both", c=sp.Integer(1))
    A1c, _, _ = amplitude("paw_t1p", 1, Bc, check=False)
    dAc1 = dfun(A1c.subs(Rs, R))
    F1 = tuple(series_l(sgn_paw * Atri(l1)[i], [l1, l2], 1) for i in range(2))
    out("[control c=1] paw_t1p A^(1) = %s ; d A^(1) = face term: %s" % (A1c, all(is0(dAc1[i] - F1[i]) for i in range(2))))
    # wrong degree: delta = 1 graphs have no 1-form component (a (P1) with e -> e + 1 would predict one)
    for name in ["path", "C4_opp", "paw_t1p"]:
        B = build(name, "both")
        N = B["N"]
        one = [m for m in B["form"] if bin(m & ((1 << N) - 1)).count("1") == N and (m >> N)]
        out("[control degree] %-8s components dt^N ^ dX (e = 1): %s" % (name, [bin(m) for m in one if not is0(B["form"][m])]))
    out("wall %.1fs" % (time.time() - t_start))
    open(os.path.join(HERE, "nl_delta1.log"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
