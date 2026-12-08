#!/usr/bin/env python3
"""Symbolic replay of the derivation chain for n_4 = Tr_{g(x)g}(P Omega^4).

Normalization V: invariant form kappa with C_ad = 2t, t = a+b+c (Vogel (a,b,c) = (v1,v2,v3)).
Inputs used:
  [derived] Tr Omega^k, Tr P Omega^k (k=1,2,3) in terms of t, d       (checked numerically in verify_n4.py)
  [derived] Omega|_g = -t, Omega|_{X2} = 0 on Lambda^2 g              (checked numerically in verify_n4.py)
  [src]     Omega|_{S^2 g} has spectrum in {-2t} u {-a,-b,-c}, -2t on C only
Everything below is an exact SymPy identity.
"""
import sympy as sp

a, b, c, d = sp.symbols('a b c d')
x = sp.Symbol('x')
t = a + b + c
e1, e2, e3 = t, a*b + b*c + c*a, a*b*c

# Traces (normalization V), derived in the text.
TrO = {0: d**2, 1: 0, 2: 4*t**2*d, 3: -2*t**3*d}
TrPO = {0: d, 1: 2*t*d, 2: 2*t**2*d, 3: 0}

# Lambda^2: eigenvalue -t on g (mult d), 0 on X2.
TrL = {k: sp.expand((TrO[k] - TrPO[k])/2) for k in range(4)}
assert sp.expand(TrL[1] - (-t)*d) == 0 and sp.expand(TrL[2] - t**2*d) == 0
assert sp.expand(TrL[3] - (-t)**3*d) == 0      # consistency of TrPO[3]=0 with Omega|_{X2}=0
assert sp.expand(TrL[0] - d*(d-1)/2) == 0

# S^2: Tr_{S^2} Omega^k = (-2t)^k + sum_x Y_x (-x)^k  =>  S_k = sum_x Y_x x^k
TrS = {k: sp.expand((TrO[k] + TrPO[k])/2) for k in range(4)}
S = {k: sp.expand((-1)**k*(TrS[k] - (-2*t)**k)) for k in range(4)}
assert sp.expand(S[0] - (d-1)*(d+2)/2) == 0
assert sp.expand(S[1] + t*(d+2)) == 0
assert sp.expand(S[2] - t**2*(3*d-4)) == 0
assert sp.expand(S[3] - t**3*(d-8)) == 0
print('S_0..S_3 =', [sp.factor(S[k]) for k in range(4)])

# Cubic relation sum_x Y_x (x-a)(x-b)(x-c) = 0
cubic = sp.expand(S[3] - e1*S[2] + e2*S[1] - e3*S[0])
print('S3-e1 S2+e2 S1-e3 S0 =', sp.factor(cubic))
assert sp.expand(cubic + (d+2)*(2*t**3 + e2*t + e3*(d-1)/2)) == 0
dsol = sp.solve(sp.Eq(2*t**3 + e2*t + e3*(d-1)/2, 0), d)[0]
dimV = (a-2*t)*(b-2*t)*(c-2*t)/(a*b*c)
assert sp.simplify(dsol - dimV) == 0
print('dim g =', sp.factor(dsol))

# Individual multiplicities (Vandermonde) vs Landsberg--Manivel
def Y(xx, yy, zz):
    return (S[2] - (yy+zz)*S[1] + yy*zz*S[0])/((xx-yy)*(xx-zz))
YaLM = -t*(b-2*t)*(c-2*t)*(b+t)*(c+t)*(3*a-2*t)/(a**2*(a-b)*b*(a-c)*c)
Ya = sp.factor(Y(a, b, c).subs(d, dimV))
assert sp.simplify(Ya - YaLM) == 0
print('dim Y2(a) =', Ya)
dimX2 = sp.factor((dimV*(dimV-1)/2 - dimV))
assert sp.simplify(dimX2 - dimV*(dimV-3)/2) == 0
print('dim X2 =', dimX2)

# n_4 in normalization V
S4 = sp.expand(e1*S[3] - e2*S[2] + e3*S[1])
n4V = sp.expand((-2*t)**4 + S4 - t**4*d)
assert sp.expand(n4V - (8*t**4 + 4*e2*t**2 - 2*e3*t - d*(3*e2*t**2 + e3*t))) == 0
# 8t^4 + 4 e2 t^2 - 2 e3 t = -2t(e3 - 2t e2 - 4t^3) = -2t e3 d  (dimension formula)
assert sp.expand(8*t**4 + 4*e2*t**2 - 2*e3*t + 2*t*(a-2*t)*(b-2*t)*(c-2*t)) == 0
assert sp.simplify(n4V.subs(d, dimV) + 3*dimV*t*(t*e2 + e3)) == 0
# Killing normalization: Omega_K = Omega_V/(2t)
n4K = -3*d*(t*e2 + e3)/(16*t**3)
p2, p3 = a**2+b**2+c**2, a**3+b**3+c**3
paper1 = d*((3*t*p2 - p3)/(16*t**3) - sp.Rational(1, 8))
assert sp.simplify(n4K - paper1) == 0
paper2 = -3*d*(t+a)*(t+b)*(t+c)/(2*t**3)
assert sp.simplify(8*n4K - 3*d - paper2) == 0
assert sp.expand((t+a)*(t+b)*(t+c) - (2*t**3 + t*e2 + e3)) == 0
print('n4 (Killing) =', sp.factor(n4K))

# Table substitutions
N = sp.Symbol('N')
fam = {
    'sl_N': ((-2, 2, N), N**2-1, -3*(N**2-1)*(N**2-4)/N**2),
    'so_N': ((-2, 4, N-4), N*(N-1)/2, -3*N*(N-1)*(N-3)*(N-4)*(N+2)/(2*(N-2)**3)),
    'sp_N': ((-2, 1, (N+4)/sp.Integer(2)), N*(N+1)/2, -3*N*(N-2)*(N+1)*(N+3)*(N+4)/(2*(N+2)**3)),
    'G2': ((-2, sp.Rational(10, 3), sp.Rational(8, 3)), 14, sp.Rational(-385, 12)),
    'F4': ((-2, 5, 6), 52, sp.Rational(-12740, 81)),
    'E6': ((-2, 6, 8), 78, sp.Rational(-975, 4)),
    'E7': ((-2, 8, 12), 133, sp.Rational(-34580, 81)),
    'E8': ((-2, 12, 20), 248, sp.Rational(-12152, 15)),
}
for name, (v, dim, tab) in fam.items():
    s = dict(zip((a, b, c), v))
    assert sp.simplify(dimV.subs(s) - dim) == 0, name
    val = sp.simplify((8*n4K - 3*d).subs(s).subs(d, dim))
    assert sp.simplify(val - tab) == 0, name
    print(f'{name}: t={sp.simplify(t.subs(s))}, dim={dim}, n4={sp.factor(n4K.subs(s).subs(d, dim))}, '
          f'8n4-3dim={sp.factor(val)}  [= tab:vogel]')
print('ALL SYMBOLIC IDENTITIES OK')
