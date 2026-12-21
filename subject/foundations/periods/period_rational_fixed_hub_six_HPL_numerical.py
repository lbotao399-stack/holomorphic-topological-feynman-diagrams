#!/usr/bin/env python3
"""Exact ordinary-MZV words for both canonical simple-pole cells."""

from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from math import comb,factorial
@lru_cache(None)
def sh(a,b):
 if not a or not b:return {a+b:1}
 out=Counter()
 for t,c in sh(a[1:],b).items():out[(a[0],)+t]+=c
 for t,c in sh(a,b[1:]).items():out[(b[0],)+t]+=c
 return dict(out)
import mpmath as M
M.mp.dps=38
from functools import lru_cache
from math import factorial
@lru_cache(None)
def H(w,x):
 if not w:return M.mpf(1)
 if not any(w):return M.log(x)**len(w)/factorial(len(w))
 if w[-1]==0:
  P=dict(sh(w[:-1],(0,)));a=P.pop(w)
  return (H(w[:-1],x)*M.log(x)-sum(d*H(v,x) for v,d in P.items()))/a
 q=[];m=0
 for a in w:
  m+=1
  if a:q.append(m);m=0
 N=320;R=[M.mpf(1)]*(N+1)
 for d in q[:0:-1]:
  S=[M.mpf(0)]*(N+1)
  for j in range(1,N+1):S[j]=S[j-1]+R[j-1]/j**d
  R=S
 return sum(x**j *R[j-1]/j**q[0] for j in range(1,N+1))
def HH(s,x):return H(tuple(map(int,s)),x)
def K(x):
 return sum(c*HH(w,x) for w,c in {'00011':8,'00101':4,'00110':4,'01001':-4,'01010':-4,'01100':-8}.items())+4*M.zeta(3)*HH('01',x)
K1=-30*M.zeta(5)+16*M.zeta(2)*M.zeta(3)
for x in [M.mpf(1)/5,M.mpf(1)/3,M.mpf(1)/2]:
 print(x,20*M.zeta(5)+2*(K(x)+K(1-x)-K1),flush=True)
