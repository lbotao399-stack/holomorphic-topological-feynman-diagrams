#!/usr/bin/env python3
from fractions import Fraction as F
def color(i,m):
 s=0
 while i:i,k=divmod(i,m);s+=k
 return s%m
def fixture(m,n):
 N=m**n
 S=[[0]*n for _ in range(m)]
 for i in range(N):
  k=color(i,m)
  for j in range(n):
   # Integer increment is exactly proportional to the interval's moment.
   S[k][j]+=(i+1)**(j+1)-i**(j+1)
 for L in S:
  for j,s in enumerate(L):
   assert F(s,(j+1)*N**(j+1))==F(1,m*(j+1))
 print('color fixtures',m,n,N,'moments through',n-1,'pass')
fixture(2,9)
fixture(3,9)
fixture(4,5)
# A left interval never matches its first moment except at the trivial cuts.
for a in (F(1,100),F(2,3),F(9,10)):
 assert (a*a-a)/2<0

import sympy as S
X=S.symbols("x")
for d in (0,1,7,8):
 p=S.chebyshevu(d+1,2*X-1)
 assert S.Poly(p,X).count_roots(0,1)==d+1
 assert S.Poly(S.gcd(p,S.diff(p,X)),X).degree()==0
 # Start with sin theta and multiply (1+cos theta)/2 for each moment.
 R={1:F(1)}
 for j in range(d+1):
  assert min(R)>=1 and max(R)<=j+1<d+2
  N={}
  for k,v in R.items():
   for l,b in ((k,v/2),(k-1,v/4),(k+1,v/4)):
    if l:N[l]=N.get(l,F(0))+b
  R=N
 print('degree',d,'exact Chebyshev switch count and all sine frequency ranges pass')
