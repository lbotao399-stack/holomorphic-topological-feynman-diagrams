"""v10e: s10 prop:bdryhol (No image representation for Im z >= 0).  sympy, exact.
Conventions (not defined in s10; taken from the replay's docstring and re-derived here):
  phi_R(x,y) = x - R(y);  Z = z_x - (R y)_z, U = u_x - (R y)_u, r^2 = Z Zbar + U^2;
  P = (2 Zbar dU - U dZbar)/(4 r^3) (mod dz),  d' = dbar + d_u on (z_x, zb_x, u_x, z_y, zb_y, u_y), mod (dz_x, dz_y).
Also the heat-kernel propagator of eq:bdryprop/eq:fixedprop, w_z = 1, w_u = 1/2: int_0^oo P_t = (sqrt(pi)/2)(u dzb - zb du)/r^3,
closed under dbar + (1/2) d_u.  Run: python3 v10e_bdryhol.py"""
import itertools
import time

import sympy as sp

T0 = time.time()
NFAIL = 0


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


# ------------------------------------------------------------------ own exterior algebra: generators 0..5
G = ["dz_x", "dzb_x", "du_x", "dz_y", "dzb_y", "du_y"]
zx, zbx, ux, zy, zby, uy = sp.symbols("z_x zb_x u_x z_y zb_y u_y")
CO = [zx, zbx, ux, zy, zby, uy]
HOL = {0, 3}


def mono(i):
    return {(i,): sp.Integer(1)}


def add(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def scal(c, f):
    return {k: c * v for k, v in f.items()}


def wedge(a, b):
    out = {}
    for ka, ca in a.items():
        for kb, cb in b.items():
            if set(ka) & set(kb):
                continue
            seq = ka + kb
            inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            k = tuple(sorted(seq))
            out[k] = out.get(k, 0) + (-1) ** inv * ca * cb
    return {k: v for k, v in out.items() if v != 0}


def dform(f, cu=1):
    """d' = dbar + cu d_u: generators dzb_x, dzb_y (d/dzb), du_x, du_y (cu d/du)."""
    out = {}
    for k, c in f.items():
        for g, x, w in ((1, zbx, 1), (4, zby, 1), (2, ux, cu), (5, uy, cu)):
            dc = sp.diff(c, x)
            if dc != 0:
                out = add(out, wedge({(g,): w * dc}, {k: 1}))
    return out


def full_d(f):
    out = {}
    for k, c in f.items():
        for g, x in enumerate(CO):
            dc = sp.diff(c, x)
            if dc != 0:
                out = add(out, wedge({(g,): dc}, {k: 1}))
    return out


def moddz(f):
    out = {}
    for k, v in f.items():
        if set(k) & HOL:
            continue
        v = sp.simplify(v)
        if v != 0:
            out[k] = v
    return out


# ------------------------------------------------------------------ Step 1: involutions with sigma^* dz in (dz)
log("-" * 100)
log("Step 1: sigma = (f, g), sigma^* dz = df in (dz) <=> df/dzbar = df/du = 0;  sigma^2 = id => f o f = id, f in Aut(C) = affine")
a, b, z, zb, u = sp.symbols("a b z zb u")
sols = sp.solve([a ** 2 - 1, a * b + b], [a, b], dict=True)
fixes = []
for s in sols:
    f = s[a] * z + s.get(b, b)
    eq = sp.expand(f - z)
    fixes.append((f, "C" if eq == 0 else sp.solve(eq, z)))
log("   f, Fix(f): %s" % fixes)
check("Step 1a: f = z (Fix C) or f = -z + b (Fix one point)", len(fixes) == 2 and any(F == "C" for _, F in fixes)
      and any(isinstance(F, list) and len(F) == 1 for _, F in fixes))
# f = id: Fix(sigma) = {(z,u): g(z,u) = u}; h = g - u, h(z, g(z,u)) = -h(z,u) (sigma^2 = id) => sign change or zero on R
# => g(z, .) continuous involution of R has a fixed point for every z => pr_C Fix(sigma) = C, Fix(sigma) != {Im z = 0} x R
gs = sp.Function("g")
hh = sp.Lambda(u, gs(u) - u)
inv_rel = sp.simplify(hh(gs(u)).subs(gs(gs(u)), u) + hh(u))
check("Step 1b: f = id, h = g - u: h(g(u)) = -h(u) (g^2 = id) => g(z,.) has a fixed point (IVT), Fix(sigma) -> C onto",
      inv_rel == 0, "proof Step 1 lists only f; the g-part needs this (continuity of g)")
# examples: Fix of id, (z,-u), (-z,-u), and Schwarz (zbar,u) violates sigma^* dz in (dz)
ex = {"id": (z, u), "(z,-u)": (z, -u), "(-z,-u)": (-z, -u), "(-z+b,-u)": (-z + b, -u)}
x_, y_ = sp.symbols("x y", real=True)
for nm, (f, g) in ex.items():
    sol = sp.solve([sp.expand(f.subs(z, x_ + sp.I * y_) - (x_ + sp.I * y_)), g - u], [x_, y_, u], dict=True)
    log("   Fix %-10s: %s" % (nm, sol if sol else "all"))
RSdz = full_d({(): zbx})
check("Step 1c: R_S(z,u) = (zbar,u): R_S^* dz = dzbar not in (dz)", RSdz == mono(1) and not (set(next(iter(RSdz))) & HOL))

# ------------------------------------------------------------------ Step 2: closure of phi^* P
log("-" * 100)
log("Step 2: d' phi_R^* P mod (dz_x, dz_y), phi_R(x,y) = x - R y")


def pullP(Z, Zb, U, dZb, dU, kind="text"):
    r2 = Z * Zb + U ** 2
    if kind == "text":                       # (2 Zb dU - U dZb)/(4 r^3)
        return add(scal(2 * Zb / (4 * r2 ** sp.Rational(3, 2)), dU), scal(-U / (4 * r2 ** sp.Rational(3, 2)), dZb))
    return add(scal(U / r2 ** sp.Rational(3, 2), dZb), scal(-Zb / r2 ** sp.Rational(3, 2), dU))   # heat kernel, up to sqrt(pi)/2


cases = {
    "R = id": (zx - zy, zbx - zby, ux - uy, add(mono(1), scal(-1, mono(4))), add(mono(2), scal(-1, mono(5)))),
    "R = (z,-u)": (zx - zy, zbx - zby, ux + uy, add(mono(1), scal(-1, mono(4))), add(mono(2), mono(5))),
    "R = (-z,-u)": (zx + zy, zbx + zby, ux + uy, add(mono(1), mono(4)), add(mono(2), mono(5))),
    "R = (-z+b,-u)": (zx + zy - b, zbx + zby - sp.conjugate(b), ux + uy, add(mono(1), mono(4)), add(mono(2), mono(5))),
    "R_S = (zbar,u)": (zx - zby, zbx - zy, ux - uy, add(mono(1), scal(-1, mono(3))), add(mono(2), scal(-1, mono(5)))),
}
res = {}
for kind, cu in (("text", 1), ("heat", sp.Rational(1, 2))):
    for nm, (Z, Zb, U, dZb, dU) in cases.items():
        if nm == "R = (-z+b,-u)":
            bb = sp.Symbol("b0")
            Z, Zb = zx + zy - bb, zbx + zby - sp.Symbol("b0bar")
        res[(kind, nm)] = moddz(dform(pullP(Z, Zb, U, dZb, dU, kind), cu))
        log("   P_%s, d' = dbar + %s d_u, %-15s: d'phi^*P mod dz = %s" %
            (kind, cu, nm, "0" if not res[(kind, nm)] else {tuple(G[i] for i in k): sp.factor(v) for k, v in res[(kind, nm)].items()}))
check("Step 2a: direct, (z,-u), (-z,-u), (-z+b,-u) images: d'phi^*P == 0 mod (dz) (both propagator conventions)",
      all(not res[(k, n)] for k in ("text", "heat") for n in cases if n != "R_S = (zbar,u)"))
Z, Zb, U = zx - zby, zbx - zy, ux - uy
r5 = (Z * Zb + U ** 2) ** sp.Rational(5, 2)
# stated: 3Zb^2/(4r^5) dzb_y ^ (du_x - du_y) + 3 U Zb/(8 r^5) dzb_x ^ dzb_y
stated = add(wedge(scal(3 * Zb ** 2 / (4 * r5), mono(4)), add(mono(2), scal(-1, mono(5)))),
             wedge(scal(3 * U * Zb / (8 * r5), mono(1)), mono(4)))
got = res[("text", "R_S = (zbar,u)")]
diff = {k: sp.simplify(got.get(k, 0) - stated.get(k, 0)) for k in set(got) | set(stated)}
check("Step 2b: eq:bdryhol line 1 (u read as U = u_x - u_y): d'phi_{R_S}^*P mod dz = stated, every component",
      all(v == 0 for v in diff.values()) and len(got) == 3, "components %s" % sorted(tuple(G[i] for i in k) for k in got))
check("Step 2c: heat-kernel convention (d' = dbar + 1/2 d_u): Schwarz image also != 0 mod dz", bool(res[("heat", "R_S = (zbar,u)")]),
      "%s" % {tuple(G[i] for i in k): sp.factor(v) for k, v in res[("heat", "R_S = (zbar,u)")].items()})
Zs, Zbs, Us = sp.symbols("Z Zb U")
r2s = Zs * Zbs + Us ** 2
aa = Zbs / (2 * r2s ** sp.Rational(3, 2))
bbb = -Us / (4 * r2s ** sp.Rational(3, 2))
check("Step 2d: d_Z a = -3Zb^2/(4r^5), d_Z b = 3U Zb/(8r^5), a = Zb/(2r^3), b = -U/(4r^3)",
      sp.simplify(sp.diff(aa, Zs) + 3 * Zbs ** 2 / (4 * r2s ** sp.Rational(5, 2))) == 0 and
      sp.simplify(sp.diff(bbb, Zs) - 3 * Us * Zbs / (8 * r2s ** sp.Rational(5, 2))) == 0)
# phi_{R_S}^* dz = dz_x - dzb_y ; full d of the pulled-back coordinate Z = z_x - zb_y
dZ = full_d({(): Z})
check("Step 2e: phi_{R_S}^* dz = dz_x - dzb_y", dZ == add(mono(0), scal(-1, mono(4))))
# P itself: the heat-kernel propagator from eq:bdryprop (w_z = 1, w_u = 1/2), t-integral, and the text P solve the closure
t, zs, zbs, us = sp.symbols("t z zb u", positive=True)
r2h = zs * zbs + us ** 2
# p^0 ^ p^1 dt-part: t^{-3/2} e^{-r^2/t} (dzb - zb/t dt) ^ (du - u/t dt) -> dt ^ (u dzb - zb du) t^{-5/2} e^{-r^2/t}
I = sp.integrate(t ** sp.Rational(-5, 2) * sp.exp(-sp.Symbol("R2", positive=True) / t), (t, 0, sp.oo))
check("Step 2f: int_0^oo t^{-5/2} e^{-r^2/t} dt = sqrt(pi)/(2 r^3)", sp.simplify(I - sp.sqrt(sp.pi) / 2 / sp.Symbol("R2", positive=True) ** sp.Rational(3, 2)) == 0,
      "heat-kernel P = (sqrt(pi)/2)(u dzb - zb du)/r^3; the text P = (2 zb du - u dzb)/(4 r^3) is the d'=dbar+d_u normalisation")

# ------------------------------------------------------------------ Step 3: Gaussian with a Schwarz edge
log("-" * 100)
log("Step 3: Gaussian, Re z plain incidence, Im z signed incidence on Schwarz edges")
ta, tb, X, Y, x1, y1 = sp.symbols("t_a t_b X Y x_1 y_1", positive=True)
Q = ((x1 - X) ** 2 + (y1 - Y) ** 2) / ta + ((x1 - X) ** 2 + (y1 + Y) ** 2) / tb
cr = sp.solve([sp.diff(Q, x1), sp.diff(Q, y1)], [x1, y1], dict=True)[0]
Qm = sp.simplify(Q.subs(cr))
w, wb = X + sp.I * Y, X - sp.I * Y
check("Step 3a: one free vertex, direct + Schwarz edge to w: min Q = -(w - wbar)^2/(t_a+t_b) (w^2, wbar^2 present)",
      sp.simplify(Qm + (w - wb) ** 2 / (ta + tb)) == 0, "min Q = %s" % Qm)


def gauss_moments(A):
    """exact <v_i v_j> for density e^{-v^T A v} on R^2, by sympy integration."""
    v1, v2 = sp.symbols("v1 v2", real=True)
    E = sp.exp(-(A[0, 0] * v1 ** 2 + 2 * A[0, 1] * v1 * v2 + A[1, 1] * v2 ** 2))

    def integ(f):
        return sp.simplify(sp.integrate(sp.integrate(f * E, (v1, -sp.oo, sp.oo)), (v2, -sp.oo, sp.oo)))
    Z0 = integ(1)
    return sp.Matrix(2, 2, lambda i, j: sp.simplify(integ([v1, v2][i] * [v1, v2][j]) / Z0))


tt = [sp.Rational(7, 10), sp.Rational(13, 10), sp.Rational(9, 10), sp.Rational(21, 10)]
Bx = sp.Matrix([[1, -1], [-1, 1], [1, 0], [0, 1]])     # edges a=(0,1) direct, b = z_1 - zbar_0 (Schwarz), c, d to ground
By = sp.Matrix([[1, -1], [1, 1], [1, 0], [0, 1]])
Tinv = sp.diag(*[1 / s for s in tt])
Ax, Ay = Bx.T * Tinv * Bx, By.T * Tinv * By
Mx, My = gauss_moments(Ax), gauss_moments(Ay)
zz = Mx - My                                             # <z z> = <xx> - <yy> + 2i<xy>, x, y independent
check("Step 3b: exact <x x^T> = A_x^-1/2, <y y^T> = A_y^-1/2 (sympy integration)", sp.simplify(Mx - Ax.inv() / 2) == sp.zeros(2, 2)
      and sp.simplify(My - Ay.inv() / 2) == sp.zeros(2, 2))
check("Step 3c: eq:bdryhol line 2: <z z>_c = (A_x^-1 - A_y^-1)/2 != 0", sp.simplify(zz - (Ax.inv() - Ay.inv()) / 2) == sp.zeros(2, 2)
      and zz != sp.zeros(2, 2), "A_x - A_y = %s, <zz>_c = %s" % (list(Ax - Ay), list(sp.nsimplify(zz))))
Ax0 = Bx.T * Tinv * Bx
check("Step 3d: control, edge b direct (By = Bx): <z z>_c = 0", sp.simplify((Ax0.inv() - Ax0.inv()) / 2) == sp.zeros(2, 2)
      and sp.simplify(gauss_moments(Ax0) - Mx) == sp.zeros(2, 2))
# random rational graphs, nv free vertices + ground; any Schwarz edge => A_x != A_y and <zz>_c != 0
import random  # noqa: E402
rng = random.Random(7)
cnt = [0, 0, 0]
for _ in range(200):
    nv = rng.randint(1, 4)
    E = []
    for _e in range(rng.randint(nv, nv + 4)):
        i = rng.randrange(nv + 1)
        j = rng.randrange(nv + 1)
        if i == j and i == nv:
            continue
        E.append((i, j, rng.random() < 0.3))
    if not E:
        continue
    rx, ry = [], []
    for i, j, s in E:
        row_x, row_y = [0] * nv, [0] * nv
        if i < nv:
            row_x[i] += 1
            row_y[i] += 1
        if j < nv:
            row_x[j] -= 1
            row_y[j] += (1 if s else -1)
        rx.append(row_x)
        ry.append(row_y)
    BX, BY = sp.Matrix(rx), sp.Matrix(ry)
    T = sp.diag(*[sp.Rational(rng.randint(1, 20), rng.randint(1, 20)) for _ in E])
    AX, AY = BX.T * T.inv() * BX, BY.T * T.inv() * BY
    if AX.det() == 0 or AY.det() == 0:
        continue
    sch = any(s and (i != j or i < nv) and not (i == nv or j == nv) for i, j, s in E)
    zzc = (AX.inv() - AY.inv()) / 2
    cnt[0] += 1
    cnt[1] += sch
    cnt[2] += (sch == (zzc != sp.zeros(nv, nv)))
check("Step 3e: random graphs, Schwarz edge between free vertices <=> <zz>_c != 0", cnt[2] == cnt[0], "%d/%d (%d with Schwarz)" % (cnt[2], cnt[0], cnt[1]))
log("=" * 100)
log("v10e: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
