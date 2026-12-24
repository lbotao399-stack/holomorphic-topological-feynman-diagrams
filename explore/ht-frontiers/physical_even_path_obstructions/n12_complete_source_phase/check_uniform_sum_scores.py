#!/usr/bin/env python3
import sys
from math import comb
from fractions import Fraction as F
import sympy as S
t=S.symbols('t')
def bern(p,l,r):
 p=S.Poly(p,t);n=p.degree()
 c=[F(p.nth(j)) for j in range(n+1)]
 return [sum(c[k]*sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(r-l)**h for h in range(min(i,k)+1)) for k in range(n+1)) for i in range(n+1)]
def certify(p,l=F(0),r=F(1),n=12):
 assert p!=0
 c=bern(p,l,r)
 if min(c)>=0 and max(c)>0:return 1
 assert n
 m=(l+r)/2
 return certify(p,l,m,n-1)+certify(p,m,r,n-1)
for m in map(int,sys.argv[1:] or ['4','6','8','10','12','14','16']):
 assert m>=4 and m%2==0
 for j in range(1,m//2):
  u=t+j
  f=S.expand(sum((-1)**k*comb(m,k)*(u-k)**(m-1) for k in range(j+1)))
  d=S.diff(f,t);dd=S.diff(f,t,2)
  L=S.expand(d*d-f*dd)
  G=S.expand(u*L-f*d)
  print(m,j,'log-concavity and log-scale curvature cells',certify(L),certify(G))
