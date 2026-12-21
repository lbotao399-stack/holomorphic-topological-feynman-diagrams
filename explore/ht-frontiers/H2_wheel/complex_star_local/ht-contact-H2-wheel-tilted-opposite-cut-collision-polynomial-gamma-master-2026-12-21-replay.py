#!/usr/bin/env python3
"""Exact algebra of tilted cut traces and H=2 half-integer coefficients."""
import sympy as S
u,v,E=S.symbols('u v E')
a,b=S.symbols('a b')
def w(j,a,b):return S.pi*S.gamma(a+b-j-1)/(S.gamma(a-j)*S.gamma(b))
def A(p):
    return S.integrate(p,v)
def master(p,a,b):
    q=A(p)
    tr=S.Poly(S.expand(q.subs(v,E*u+1-E)-q.subs(v,E*u)),u)
    return S.simplify(sum(c*w(j,a,b) for (j,),c in tr.terms()))
p=S.Rational(11,2)
assert master(S.Integer(1),p,p)==S.simplify((1-E)*w(0,p,p))
assert S.simplify(master(u,p,p)-(1-E)*w(0,p-1,p))==0
assert S.simplify(master(1-u,p,p)-(1-E)*w(0,p-1,p))==0
assert w(0,p-1,p)==S.Rational(65536,315)
for j in range(9):
 for k in range(9-j):
  q=A(u**j*v**k)
  assert S.expand(q.subs(v,E*u+1-E)-q.subs(v,E*u)).subs(E,1)==0
print("tilted two-cut polynomial moment trace algebra EXIT0; exact linear physical Gamma ratio",w(0,p-1,p))
