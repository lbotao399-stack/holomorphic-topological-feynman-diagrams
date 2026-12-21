#!/usr/bin/env python3
"""Exact finite-band identities on representative signed polynomials."""
from fractions import Fraction as F
from math import comb,prod
D=7
P=[F(((-1)**j)*(j+2),j+1) for j in range(D+1)]
xi=F(2,7); y=F(3,11)
def moments(w,d):
 M=[F(1)]+[F(0)]*d
 for a in w:
  M=[sum(F(comb(j,l),j-l+1)*M[l]*a**(j-l) for l in range(j+1)) for j in range(d+1)]
 return M
def eval_avg(p,x,w):
 M=moments(w,len(p)-1)
 return sum(c*sum(comb(j,l)*x**(j-l)*M[l] for l in range(j+1)) for j,c in enumerate(p))
def deriv(p,k):
 return [prod(range(j-k+1,j+1))*p[j] for j in range(k,len(p))]
def tab(k,d,m):
 out=F(0)
 for j in range(k+1):
  x=xi+y*(1-d)*j
  w=[y]*(m-k)+[y*d]*k
  out+=(-1)**(k-j)*comb(k,j)*eval_avg(P,x,w)
 return out/(y*(1-d))**k
def check(m):
 for k in range(1,min(m,7)+1):
  q=deriv(P,k);L=(7-k)//2
  ds=[F(1,2**i) for i in range(1,L+2)]
  zs=[d*(1-d) for d in ds]
  Ts=[tab(k,d,m) for d in ds]
  assert all(T==tab(k,1-d,m)==eval_avg(q,xi,[y]*(m-k)+[y*d]*k+[y*(1-d)]*k) for T,d in zip(Ts,ds))
  e=sum(T*prod(-zs[j]/(zs[i]-zs[j]) for j in range(len(zs)) if j!=i) for i,T in enumerate(Ts))
  assert e==eval_avg(q,xi,[y]*m)
 print('m=',m,': finite-width FTC, reflection and exact interpolation for every available derivative order pass')
for m in (2,4,6,8,10):check(m)
