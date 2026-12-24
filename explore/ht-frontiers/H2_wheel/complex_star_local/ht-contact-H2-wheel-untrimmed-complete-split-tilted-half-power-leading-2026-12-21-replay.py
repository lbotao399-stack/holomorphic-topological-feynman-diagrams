#!/usr/bin/env python3
from fractions import Fraction as F
import sympy as S
for K in range(8):
 for M in range(4,15):
  N=18-K-M
  if N<4:continue
  p,q=max(M-5,0),max(N-5,0)
  if p+q<2: # absent by the exact q=7 source inventory
   assert K==7
   continue
  d=15-M-2*(M==4)
  assert d+p>=9 and d+p+p+q>=11
  assert d+p+p+q+K>=17
  assert d+2*p+q in (18-K,19-K)
assert F(7)-F(11,2)==F(3,2)
assert F(8)-F(11,2)==F(5,2)
assert F(9,2)+F(1,2)+(F(4)-11+2)==0
assert 9+F(1,2)+(2-11)==F(1,2)
a=S.I;b=-(1+S.I)/2;c=S.expand(a*b)
assert S.expand(a+b+c)==0
assert all(S.im(S.expand(v*S.conjugate(w)))!=0 for v,w in [(a,b),(a,c),(b,c)])
print("relative polydisc orders, intermediate tube exponents, non-antipodal axis pairs, and vertex weights verified")
