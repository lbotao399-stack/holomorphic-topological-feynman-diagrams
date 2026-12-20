#!/usr/bin/env python3
"""Exact finite cutoffs of the rational Fourier series for the two six-star moments."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from collections import Counter
from math import prod, factorial

def approx(m,N,logged):
  S0=F(0)
  ll=[(e,prod(e)) for e in product((-1,1),repeat=m)]
  for n in combinations_with_replacement(range(1,N+1),m):
    s=sum(n)
    if s%2:continue
    angular=sum(c*abs(sum(x*y for x,y in zip(e,n))) for e,c in ll)
    if not angular:continue
    aa=[1]
    for u in n:
       bb=[0]*(len(aa)+1)
       for j,v in enumerate(aa):bb[j]+=v;bb[j+1]+=u*v
       aa=bb
    radial=sum(F(v*factorial(j+logged),s**(j+logged+1)) for j,v in enumerate(aa))
    perm=factorial(m)//prod(factorial(c) for c in Counter(n).values())
    S0+=F(perm*angular,prod(x*x for x in n))*radial
  return -2**(m-1)*(6 if logged else 1)*S0

for N in (3,5,8,12,16):
  print(N,*(float(approx(m,N,L)) for m,L in ((6,0),(4,2))),flush=True)
