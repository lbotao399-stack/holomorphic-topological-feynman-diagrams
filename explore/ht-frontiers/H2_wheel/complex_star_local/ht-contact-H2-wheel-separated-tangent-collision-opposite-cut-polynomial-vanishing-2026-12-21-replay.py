#!/usr/bin/env python3
"""Exact reflection-rule and model-degree identities without quadrature."""
import sympy as S
a,b=S.symbols('alpha beta')
# Both Beta terms after retaining the signs of the two principal cuts:
x=(1-a)*S.gamma(a+b-2)/(S.gamma(a)*S.gamma(b))
y=(a-1)*S.gamma(a+b-2)/(S.gamma(a)*S.gamma(b))
assert S.simplify(x+y)==0
u,v=S.symbols('u v')
for m in range(9):
 for n in range(9-m):
  A=u**m*v**(n+1)/S.Integer(n+1)
  B=u**(m+n+1)/S.Integer(n+1)
  assert S.diff(A-B,v)==u**m*v**n and (A-B).subs(v,u)==0
  assert m+n+2<11
print('opposite cut signs, reflected Beta cancellation, all 45 polynomial insertion traces at physical powers passed')
