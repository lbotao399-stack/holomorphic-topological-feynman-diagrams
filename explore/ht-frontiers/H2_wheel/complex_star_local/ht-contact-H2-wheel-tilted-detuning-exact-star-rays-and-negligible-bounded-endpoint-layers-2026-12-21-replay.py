#!/usr/bin/env python3
import sympy as S
from fractions import Fraction as F
e,s=S.symbols("epsilon s",real=True)
a=S.I;b=-(1-e)*(1+S.I)/2;c=S.expand(a*b)
U=lambda x,y,z:c*x*y+a*x*z+b*y*z
x=s;y=s/(1-e);z=s
assert S.cancel(U(x,y,z))==0
assert S.cancel(U(1-x,1-y,1-z)-S.I*e*(1-s))==0
ux=c*y+a*z;uy=c*x+b*z
assert S.simplify(S.re(ux)*S.im(uy)-S.im(ux)*S.re(uy)+F(1,2)*(1-e)*s*s)==0
assert S.diff((s-e)/(1-e),s)==1/(1-e)
for K in range(8):
 for M in range(4,15):
  N=18-K-M
  if N<4:continue
  p,q=max(M-5,0),max(N-5,0)
  d=15-M-2*(M==4)
  assert d+2*p>=9
  assert d+2*p+q+min(K,F(9,2))-F(27,2)>=2
print("exact tilted stars/ray companion/Jacobian, transverse boundary crossing, and all scaled endpoint row exponents >=2")
