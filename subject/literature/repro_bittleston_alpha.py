#!/usr/bin/env python3
"""Bittleston 2211.06417: (C.11), (C.14), (C.15) l.1-3, and the defect-route assembly (5.18)-(5.25):
alpha = 2/(5 pi^2), beta^{2,2}_{5,5} = 7/(5 pi^2) (two external-leg choices), beta_{4,4} = 3/(8 pi^2).

Integrals: REPO explore/line-defects/chain.py `integrated` (grounded two-vertex network between the defect
points w=z_1, z=z_4; Schwinger simplex u+v+s=1; exact sympy rationals), imported read-only.
Normalization conversion: pi^2 (w-z) I = pref * (-2i)^6 * integrated(...), pref from (5.17):
  pref = 2^2 3^2 * [k_chi k_h f(m_12) f(m_34)] / [4*4*f(2)*f(2)],  f(m) = (m+2)!/2!,
  k = degree of the external leg in v, m = number of v-derivatives on the end propagator |Z|^{-6}
  (D_{a,b} plus one Poisson derivative).  k=4, m=2: 36;  k=3, m=1: 81/64.
Assembly: (5.14) with w=z_1=z_0+e/2, z=z_4=z_0-e/2, e=z_14; residue in e at fixed z_0;
classical OPE (2.21) w[m,n](e) wt[k,l](0) ~ (ml-nk)/e wt[m+k-1,n+l-1](0); midpoint constant term
K(w[m,n],wt[k,l]) = :w wt: - (1/2) d c_1  (= (1/2):{w,wt}: of (5.20)); both orientations (Fig. 10a, 10b:
w <-> wt at fixed I_{abcd}); bilocal term (5.23) with OPE (4.2)/(4.4) at base point z_4; sum = 0.
Terms z_0 d(wt[0,0]) are converted by integration by parts over z_0: z_0 d wt -> -wt.
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("REPO_ROOT", os.path.normpath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(REPO, "explore", "line-defects"))
import sympy as sp
from math import factorial
import chain

w, z = chain.w, chain.z
pi = sp.pi
z0, e = sp.symbols('z0 e')

def f(m):
    return sp.Rational(factorial(m + 2), 2)

def pref(k_chi, k_h, m12, m34):
    return sp.Integer(36)*k_chi*k_h*f(m12)*f(m34)/(4*4*f(2)*f(2))

# name: hol, bar, den, linear (chi ~ z v^k), k, (a,b,c,d), printed pi^2 (w-z) I
CASES = {
    "C.11":     ((3, 0, 0, 3), (1, 1, 1, 1), (5, 3, 5), True, 4, (1, 0, 0, 1), -(22*w + 13*z)/35),
    "C.14":     ((3, 0, 0, 3), (0, 2, 2, 0), (5, 3, 5), True, 4, (0, 1, 1, 0), -2*(4*w + 3*z)/35),
    "C.15 l.1": ((2, 0, 0, 2), (0, 1, 1, 0), (4, 3, 4), False, 3, (0, 0, 0, 0), -sp.Rational(3, 16)),
    "C.15 l.2": ((3, 0, 0, 3), (1, 1, 1, 1), (5, 3, 5), False, 4, (1, 0, 0, 1), -sp.Integer(1)),
    "C.15 l.3": ((3, 0, 0, 3), (0, 2, 2, 0), (5, 3, 5), False, 4, (0, 1, 1, 0), -sp.Rational(2, 5)),
}
print("part 1: integrals, pi^2 (w-z) I_{abcd}")
I = {}
for name, (hol, bar, den, lin, k, jets, printed) in CASES.items():
    a, b, c, d = jets
    p = pref(k, k, a + b + 1, c + d + 1)
    value, radial = chain.integrated(hol, bar, den, lin)
    val = sp.expand(p*(-2*sp.I)**6*value)
    I[name] = (val, jets)
    print("  (%s) jets %s pref %s: %s   printed %s   %s" % (name, jets, p, val, printed,
          "MATCH" if sp.expand(val - printed) == 0 else "DIFFER"))

z14 = sp.Symbol('z14')
print("(5.18): pi^2 z14 I_abcd at w = z0 + z14/2, z = z0 - z14/2")
for name, printed in (("C.11", -(9*z14 + 70*z0)/70), ("C.14", -(2*z14 + 28*z0)/70)):
    v = sp.expand(I[name][0].subs({w: z0 + z14/2, z: z0 - z14/2}, simultaneous=True))
    print("  I_%s: %s   printed %s   %s" % ("".join(map(str, I[name][1])), v, sp.expand(printed),
          "MATCH" if sp.expand(v - printed) == 0 else "DIFFER"))

# ---------------------------------------------------------------- part 2: operator algebra
WT = sp.Symbol('wt00'); DWT = sp.Symbol('d_wt00')
def NO(m, n, k, l):
    return sp.Symbol('N[w%d%d,wt%d%d]' % (m, n, k, l))      # :w[m,n] wt[k,l]:, base point of wt
def wt(m, n):
    if (m, n) == (0, 0):
        return WT
    return sp.Symbol('wt%d%d' % (m, n))
def dwt(m, n):
    if (m, n) == (0, 0):
        return DWT
    return sp.Symbol('d_wt%d%d' % (m, n))
def c1(m, n, k, l):
    """w[m,n](x) wt[k,l](0) ~ c1/x, (2.21)."""
    co = m*l - n*k
    if co == 0 or m + k - 1 < 0 or n + l - 1 < 0:
        return 0, 0
    return co, (m + k - 1, n + l - 1)
def residue_loop(num, wpos, wj, wtj):
    """Res_e [num(z0,e)/e * X(z1) Y(z4)] at fixed z0; wpos='z1' (X=w) or 'z4' (Y=w)."""
    P = sp.Poly(sp.expand(num), e)
    n1 = P.coeff_monomial(e)
    n0 = sp.expand(num - n1*e)
    co, idx = c1(*wj, *wtj)
    s = 1 if wpos == 'z1' else -1
    out = n0*NO(*wj, *wtj)
    if co:
        out += s*n1*co*wt(*idx) - n0*sp.Rational(1, 2)*co*dwt(*idx)
    return sp.expand(out)

def loop_total(names):
    tot = 0
    for name in names:
        val, (a, b, c, d) = I[name]
        num = sp.expand(val.subs({w: z0 + e/2, z: z0 - e/2}, simultaneous=True))   # = pi^2 e I
        tot += residue_loop(num, 'z1', (a, b), (c, d))     # Fig. 10a: w[a,b](z1) wt[c,d](z4)
        tot += residue_loop(num, 'z4', (c, d), (a, b))     # Fig. 10b: wt[a,b](z1) w[c,d](z4)
    return sp.expand(tot/pi**2)

def ibp(expr):
    """z0 * d(wt) -> -wt under the z0 integral."""
    expr = sp.expand(expr)
    out = 0
    for t in sp.Add.make_args(expr):
        if t.has(DWT):
            co = sp.expand(t/DWT)
            assert sp.Poly(co, z0).degree() <= 1
            out += -co.coeff(z0, 1)*WT
            assert co.coeff(z0, 0) == 0, "constant d(wt) term left"
        else:
            out += t
    return sp.expand(out)

alpha, b22, b44 = sp.symbols('alpha beta22 beta44')
Sigma = NO(1, 0, 0, 1) + NO(0, 1, 1, 0)
# bilocal (5.23): (1/2pi i)^2 int dz0 oint de f(z1) w[4,0](z1) w[0,4](z4), OPE (4.4) at z4 (beta^{3,1}, beta^{1,3}
# channels not probed), wt(z4) = sum_j (-e/2)^j/j! d^j wt(z0)
DER = [WT, DWT] + [sp.Symbol('d%d_wt00' % j) for j in range(2, 4)]
def taylor(k0, order):
    return sum((-e/2)**j/sp.factorial(j)*DER[k0 + j] for j in range(order + 1 - k0))
def bilocal(fz1):
    ope = alpha*(taylor(0, 3)/e**2 + taylor(1, 3)/(2*e)) + b22*Sigma/e
    return sp.expand(sp.expand(fz1*ope).coeff(e, -1))

print("part 2: assembly (overall factor 1/(2 pi i) on both sides)")
# alpha and beta22 from chi ~ z (v^1)^4, h ~ (v^2)^4 dzbar: (5.18) = (C.11), (C.14)
L = loop_total(["C.11", "C.14"])
B = bilocal(z0 + e/2)          # chi ~ z: f(z1) = z1
print("  loop (5.22):     ", L)
print("  bilocal (5.24):  ", B)
eqs = sp.expand(ibp(L + B))
sol = sp.solve([eqs.coeff(WT), sp.expand(eqs.coeff(NO(1, 0, 0, 1))), sp.expand(eqs.coeff(NO(0, 1, 1, 0)))],
               [alpha, b22], dict=True)
print("  solution:", sol, "  residual d(wt) terms before ibp:", sp.expand(L + B).coeff(DWT))
# beta22 from chi ~ (v^1)^4, h ~ (v^2)^4 dzbar: (C.15) l.2, l.3
L2 = loop_total(["C.15 l.2", "C.15 l.3"])
B2 = bilocal(sp.Integer(1))
eq2 = sp.expand(ibp(L2 + B2))
sol2 = sp.solve([sp.expand(eq2.coeff(NO(1, 0, 0, 1))), sp.expand(eq2.coeff(NO(0, 1, 1, 0)))], [b22], dict=True)
print("  chi ~ (v^1)^4: loop", L2, "; beta22 =", sol2, "; wt00 coefficient (alpha-free check):",
      sp.expand(eq2.coeff(WT)))
# beta44 from chi ~ (v^1)^3, h ~ (v^2)^3 dzbar: (C.15) l.1 and OPE (4.2) w[3,0](x) w[0,3](0) ~ beta44/x :w00 wt00:
L3 = loop_total(["C.15 l.1"])
eq3 = sp.expand(L3 + b44*NO(0, 0, 0, 0))
sol3 = sp.solve([eq3.coeff(NO(0, 0, 0, 0))], [b44], dict=True)
print("  chi ~ (v^1)^3: loop", L3, "; beta44 =", sol3)
ok = (sol and sp.simplify(sol[0][alpha] - 2/(5*pi**2)) == 0 and sp.simplify(sol[0][b22] - 7/(5*pi**2)) == 0
      and sol2 and sp.simplify(sol2[0][b22] - 7/(5*pi**2)) == 0 and sol3 and sp.simplify(sol3[0][b44] - 3/(8*pi**2)) == 0)
print("RESULT alpha = %s, beta^{2,2}_{5,5} = %s (and %s), beta_{4,4} = %s; printed (5.25), §5.3: 2/(5 pi^2), 7/(5 pi^2), 3/(8 pi^2): %s"
      % (sol[0][alpha], sol[0][b22], sol2[0][b22], sol3[0][b44], "MATCH" if ok else "DIFFER"))
