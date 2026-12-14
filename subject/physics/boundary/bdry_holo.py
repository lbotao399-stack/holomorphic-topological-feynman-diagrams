#!/usr/bin/env python3
r"""Boundary in a holomorphic direction (Im z >= 0): closure of image propagators, real-pair Gaussian of the Schwarz image.
Record: subject/physics/boundary/BOUNDARY_THEORIES.md section 4.

P = (2 zbar du - u dzbar)/(4 r^3), r^2 = |z|^2 + u^2  (3d (1,1) propagator mod dz; REPO explore/physics/3dN2-supercharge/REPORT.md, GKW form).
d' = dbar + d_u acts mod the ideal (dz_x, dz_y).  Image of the edge x -> y under an involution R of C x R: P(phi(x,y)), phi = x - R y.

usage (REPO root): python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary/bdry_holo.py
"""
import sys

sys.dont_write_bytecode = True
import math
import time

import numpy as np
import sympy as sp
from scipy import integrate

T0 = time.time()
NP, NF = 0, 0


def check(name, ok, detail=""):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print(("PASS " if ok else "FAIL ") + name + ("   " + detail if detail else ""))


# ------------------------------------------------------------------ exterior algebra over sympy, generators by name
GENS = ["dzx", "dzbx", "dux", "dzy", "dzby", "duy"]
IDX = {g: k for k, g in enumerate(GENS)}


def f_wedge(a, b):
    out = {}
    for ka, ca in a.items():
        for kb, cb in b.items():
            if set(ka) & set(kb):
                continue
            seq = list(ka) + list(kb)
            p = [IDX[g] for g in seq]
            s = 1
            for i in range(len(p)):
                for j in range(i + 1, len(p)):
                    if p[i] > p[j]:
                        s = -s
            key = tuple(sorted(seq, key=lambda g: IDX[g]))
            out[key] = out.get(key, 0) + s * ca * cb
    return {k: v for k, v in out.items() if v != 0}


def f_add(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return out


zx, zbx, ux, zy, zby, uy = sp.symbols("z_x zb_x u_x z_y zb_y u_y")
COORD = {"dzx": zx, "dzbx": zbx, "dux": ux, "dzy": zy, "dzby": zby, "duy": uy}


def f_d(f):
    out = {}
    for k, c in f.items():
        for g, x in COORD.items():
            dc = sp.diff(c, x)
            if dc != 0:
                out = f_add(out, f_wedge({(g,): dc}, {k: 1}))
    return out


def mod_dz(f):
    return {k: sp.simplify(v) for k, v in f.items() if "dzx" not in k and "dzy" not in k and sp.simplify(v) != 0}


def propagator(Z, Zb, U, dZ, dZb, dU):
    """P(Z, U) = (2 Zb dU - U dZb)/(4 r^3) pulled back; dZ unused (P has no dz component)."""
    r3 = (Z * Zb + U ** 2) ** sp.Rational(3, 2)
    return f_add({k: 2 * Zb / (4 * r3) * c for k, c in dU.items()}, {k: -U / (4 * r3) * c for k, c in dZb.items()})


print("bdry_holo.py")
print("=" * 100)
print("[H1] d'-closure of image propagators, x = (z_x,u_x), y = (z_y,u_y); phi = x - R y")
cases = {
    "direct      R = id          ": (zx - zy, zbx - zby, ux - uy, {("dzx",): 1, ("dzy",): -1}, {("dzbx",): 1, ("dzby",): -1}, {("dux",): 1, ("duy",): -1}),
    "topological R(z,u) = (z,-u) ": (zx - zy, zbx - zby, ux + uy, {("dzx",): 1, ("dzy",): -1}, {("dzbx",): 1, ("dzby",): -1}, {("dux",): 1, ("duy",): 1}),
    "hol. invol. R(z,u) = (-z,-u)": (zx + zy, zbx + zby, ux + uy, {("dzx",): 1, ("dzy",): 1}, {("dzbx",): 1, ("dzby",): 1}, {("dux",): 1, ("duy",): 1}),
    "Schwarz     R(z,u) = (zb,u) ": (zx - zby, zbx - zy, ux - uy, {("dzx",): 1, ("dzby",): -1}, {("dzbx",): 1, ("dzy",): -1}, {("dux",): 1, ("duy",): -1}),
}
res = {}
for name, (Z, Zb, U, dZ, dZb, dU) in cases.items():
    P = propagator(Z, Zb, U, dZ, dZb, dU)
    dP = mod_dz(f_d(P))
    res[name] = dP
    print("     %s  d'P mod dz: %s" % (name, "0" if not dP else {k: sp.factor(v) for k, v in dP.items()}))
check("H1a direct, topological image, holomorphic-involution image: d'P = 0 mod (dz_x, dz_y)",
      all(not res[n] for n in list(cases)[:3]))
sch = res[list(cases)[3]]
# expected: phi^*(dP) mod dz with phi^* dz = dz_x - dzbar_y  ->  - d_z a  dzbar_y ^ phi^*du ,  a = zbar/(2 r^3) ;  d_z a = -3 zbar^2/(4 r^5)
Zs, Zbs, Us = zx - zby, zbx - zy, ux - uy
r5 = (Zs * Zbs + Us ** 2) ** sp.Rational(5, 2)
# 3 Zb^2/(4 r^5) dzbar_y ^ (du_x - du_y)  in sorted keys: (du_x, dzbar_y) -> -3 Zb^2/(4 r^5), (dzbar_y, du_y) -> -3 Zb^2/(4 r^5)
exp_ = {("dux", "dzby"): -3 * Zbs ** 2 / (4 * r5), ("dzby", "duy"): -3 * Zbs ** 2 / (4 * r5)}
okS = bool(sch) and all(sp.simplify(sch.get(k, 0) - v) == 0 for k, v in exp_.items())
# the dzbar_y ^ dzbar_x term: d_z b = d_z(-u/(4 r^3)) = 3 u zbar/(8 r^5), coefficient of dz ^ dzbar -> (-dzbar_y) ^ dzbar_x
okS = okS and sp.simplify(sch.get(("dzbx", "dzby"), 0) - 3 * Us * Zbs / (8 * r5)) == 0
check("H1b Schwarz image: d'P mod dz = 3 zbar^2/(4 r^5) dzbar_y^(du_x - du_y) + 3 u zbar/(8 r^5) dzbar_x^dzbar_y != 0", okS,
      "components %s" % sorted(sch))

print("-" * 100)
print("[H2] HT-compatible involutions: sigma^* dz in (dz)  =>  sigma = (f(z), g(z,zb,u)), f holomorphic")
a_, b_ = sp.symbols("a b")
z = sp.Symbol("z")
# holomorphic involutions of C: f(f(z)) = z with f affine (automorphisms of C are affine): f = a z + b, a^2 = 1, b(a+1) = 0
sol = sp.solve([a_ ** 2 - 1, b_ * (a_ + 1)], [a_, b_], dict=True)
fixed = []
for s in sol:
    f = s[a_] * z + s.get(b_, b_)
    fx = sp.solve(sp.Eq(f, z), z)
    fixed.append((f, "C" if f == z else fx))
print("     affine involutions f and Fix(f): %s" % fixed)
check("H2 Fix(f) is C (f = id) or one point (f = -z + b): never the real curve Im z = 0 (codim 1 in C)",
      all(F == "C" or (isinstance(F, list) and len(F) == 1) for _, F in fixed))

print("-" * 100)
print("[H3] Schwarz image inside the Gaussian: real-pair form, exponent and sources")
# one free vertex z_1, fixed w (off the real axis); edge a direct |z_1 - w|^2/t_a, edge b Schwarz image |z_1 - wbar|^2/t_b
ta, tb, x1, y1, X, Y = sp.symbols("t_a t_b x_1 y_1 X Y", positive=True)
Q = ((x1 - X) ** 2 + (y1 - Y) ** 2) / ta + ((x1 - X) ** 2 + (y1 + Y) ** 2) / tb
crit = sp.solve([sp.diff(Q, x1), sp.diff(Q, y1)], [x1, y1], dict=True)[0]
Qmin = sp.simplify(Q.subs(crit))
w, wb = sp.symbols("w wbar")
zcen = sp.simplify(crit[x1] + sp.I * crit[y1])
check("H3a min Q = 4 (Im w)^2/(t_a+t_b) = -(w - wbar)^2/(t_a+t_b): w^2, wbar^2 terms (HT class: only w wbar)",
      sp.simplify(Qmin - 4 * Y ** 2 / (ta + tb)) == 0, "Qmin = %s" % Qmin)
check("H3b <z_1> = (t_b w + t_a wbar)/(t_a+t_b): antiholomorphic in the fixed point", sp.simplify(zcen - ((tb * (X + sp.I * Y) + ta * (X - sp.I * Y)) / (ta + tb))) == 0,
      "<z_1> = %s" % zcen)
# two free vertices: A_x != A_y.  edges a = (0,1) direct, b = (1,0) Schwarz (z_1 - zbar_0), c = (0, ground), d = (1, ground)
t = [0.7, 1.3, 0.9, 2.1]
Bx = np.array([[1, -1], [-1, 1], [1, 0], [0, 1]], float)      # x-incidence (b: x_1 - x_0)
By = np.array([[1, -1], [1, 1], [1, 0], [0, 1]], float)       # y-incidence (b: y_1 + y_0)
Ax = Bx.T @ np.diag([1 / s for s in t]) @ Bx
Ay = By.T @ np.diag([1 / s for s in t]) @ By
lam = np.array([0.8, -0.5])


def gauss2(A, src):
    """int_{R^2} e^{-v^T A v + src.v} d^2v / pi  (src complex)"""
    def f(b, a, part):
        v = np.array([a, b])
        val = np.exp(-v @ A @ v + src @ v)
        return val.real if part == 0 else val.imag
    L = 12.0
    re = integrate.dblquad(lambda b, a: f(b, a, 0), -L, L, -L, L, epsabs=1e-12, epsrel=1e-11)[0]
    im = integrate.dblquad(lambda b, a: f(b, a, 1), -L, L, -L, L, epsabs=1e-12, epsrel=1e-11)[0]
    return complex(re, im) / math.pi


Iq = gauss2(Ax, lam.astype(complex)) * gauss2(Ay, 1j * lam)    # e^{lam.z} = e^{lam.x} e^{i lam.y}
Ic = (np.linalg.det(Ax) * np.linalg.det(Ay)) ** -0.5 * math.exp(lam @ (np.linalg.inv(Ax) - np.linalg.inv(Ay)) @ lam / 4)
check("H3c two free vertices, Schwarz pattern: int e^{-Q + lam.z} d^2z_0 d^2z_1/pi^2 = (det A_x det A_y)^{-1/2} exp(lam(A_x^-1 - A_y^-1)lam/4)",
      abs(Iq - Ic) < 1e-9, "Q=%.12f%+.1ei  closed=%.12f   ||A_x - A_y|| = %.3f" % (Iq.real, Iq.imag, Ic, np.abs(Ax - Ay).max()))
Iq0 = gauss2(Ax, lam.astype(complex)) * gauss2(Ax, 1j * lam)
check("H3d control, no image (A_y = A_x): = 1/det A, independent of lam (HT: <z z> = 0)", abs(Iq0 - 1 / np.linalg.det(Ax)) < 1e-9,
      "%.12f vs %.12f" % (Iq0.real, 1 / np.linalg.det(Ax)))
print("     <z z>_c = <xx> - <yy> = (A_x^-1 - A_y^-1)/2 = %s  (nonzero: holomorphic sources contract with each other)" %
      np.round((np.linalg.inv(Ax) - np.linalg.inv(Ay)) / 2, 6).tolist())
print("=" * 100)
print("checks: %d PASS, %d FAIL;  wall %.1f s" % (NP, NF, time.time() - T0))
