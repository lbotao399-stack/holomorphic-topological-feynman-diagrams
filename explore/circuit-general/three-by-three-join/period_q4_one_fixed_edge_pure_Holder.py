#!/usr/bin/env python3
"""Exact weight-fourteen words and outward enclosure for the q=4 one-edge graph sum."""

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
@lru_cache(None)
def prodw(n1,n2):
 if n1==n2==0:return {():1}
 p=(1,) if n1 else (0,1)
 out=Counter()
 for w,c in (prodw(n1-1,n2) if n1 else prodw(0,n2-1)).items():
  for t,e in sh(p,w).items():out[t]+=c*e
 return dict(out)
def idxs(w):
 last=-1
 out=[]
 for i,x in enumerate(w):
  if x:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(None)
def pidx(n1,n2):
 return {idxs(w):c for w,c in prodw(n1,n2).items()} if n1+n2 else {}
@lru_cache(None)
def st(a,b):
 if not a or not b:return {a+b:1}
 out=Counter()
 for t,c in st(a[1:],b).items():out[(a[0],)+t]+=c
 for t,c in st(a,b[1:]).items():out[(b[0],)+t]+=c
 for t,c in st(a[1:],b[1:]).items():out[(a[0]+b[0],)+t]+=c
 return dict(out)

@lru_cache(None)
def disk(n,p,q,mix):
 out=Counter()
 for np in range(n+1):
  nm=n-np
  a=F((-1)**(nm+q)*2**(n+1)*(-2)**p*comb(n,np)*(-1 if mix else 1))
  for hp in range(q+1):
   hm=q-hp
   for lp in range(np+1):
    for lm in range(nm+1):
     j=lp+lm+p
     c=a*comb(q,hp)*comb(np,lp)*comb(nm,lm)*F(factorial(j),2**(j+1))
     U=pidx(lp+hp,np-lp); V=pidx(lm+hm,nm-lm)
     if not U:continue  # no positive frequency to pair
     if mix:V={(0,)+v:d for v,d in (V or {():1}).items()}
     for u,d in U.items():
      for v,e in V.items():
       for t,f in st(u[1:],v[1:]).items():out[(u[0]+v[0]+j+1,)+t]+=c*d*e*f
 return {k:v for k,v in out.items() if v}
@lru_cache(None)
def master(n,p,q,mix):
 out=Counter(disk(n,p,q,mix))
 for r in range(q+1):
  factor=(-1)**(n+p+q-r)*comb(q,r)
  if mix:
   for word,c in disk(n,p+q-r,r,True).items():out[word]-=factor*c
  for word,c in disk(n,p+q-r,r,False).items():out[word]+=factor*c
 return {k:v for k,v in out.items() if v}
def ordinary(raw):
 out=Counter()
 for (i,j,k,l,n,p,q),cs in raw:
  assert (i,j,k,l) in [(-1,0,-1,0),(-1,0,0,-1)]
  for word,c in master(n,p,q,l==-1).items():out[word]+=F(cs)*c
 out={k:v for k,v in out.items() if v}
 assert all(k[0]>=2 for k in out)
 return out

from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import re
N=255
# For n >= N+1, n^14 <= 2^(n/2); checked at the first n,
# then (1+1/n)^18 <= 2 propagates the squared inequality.
assert (N+1)**28 <= 2**(N+1) and (N+2)**28 <= 2*(N+1)**28
tail=F(4,2**(N//2))
def indices(w):
 out=[]
 last=-1
 for i,a in enumerate(w):
  if a:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(None)
def half(*ix):
 if not ix:return (F(1),F(1))
 assert len(ix)<=19
 A=[F(1)]*(N+1)
 for p in ix[:0:-1]:
  B=[F(0)]*(N+1)
  for j in range(1,N+1):B[j]=B[j-1]+A[j-1]/j**p
  A=B
 s=sum((A[j-1]/(2**j*j**ix[0]) for j in range(1,N+1)),F(0))
 return s,s+tail
def prod(a,b):
 assert a[0]>=0 and b[0]>=0
 return a[0]*b[0],a[1]*b[1]
@lru_cache(None)
def z(*ix):
 w=tuple(y for a in ix for y in (0,)*(a-1)+(1,))
 K=[prod(half(*indices(tuple(1-a for a in w[:k][::-1]))),half(*indices(w[k:]))) for k in range(len(w)+1)]
 return sum((t[0] for t in K),F(0)),sum((t[1] for t in K),F(0))
def enclose(E):
 lo=hi=F(0)
 for mon,c in E.items():
  Q=F(1),F(1)
  for f in mon:
   s,_,h=f.decode().partition('^')
   ns=tuple(map(int,re.findall(r'z(\d+)',s)))
   u,v=z(*ns); p=int(h or 1)
   Q=prod(Q,(u**p,v**p))
  lo+=c*(Q[0] if c>=0 else Q[1])
  hi+=c*(Q[1] if c>=0 else Q[0])
 return lo,hi



V=master(6,0,1,False)
assert all(w[0]>=2 and sum(w)==14 for w in V)
from hashlib import sha256
import json
p=sha256(json.dumps([(w,str(c)) for w,c in sorted(V.items())],separators=(',',':')).encode()).hexdigest()
assert len(V)==204 and p=='59b14f63199a5efa26ef54711c1788a4a51c217b2f5756e5c752a8e3392f0d2e'
print('W14 A6[Y] exact ordinary word digest',len(V),p,flush=True)
if '--emit' in __import__('sys').argv:
 for w,c in sorted(V.items()): print('WORD',w,str(F(-7,720)*c))
# Physical q4 one-edge normalization: (-1)^3*7/6!
E={(''.join('z'+str(a) for a in w).encode(),):F(-7,720)*c for w,c in V.items()}
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=42;lo,hi=enclose(E)
 assert F('11.7610828511783908447003211281534083')<lo<hi<F('11.7610828511783908447003211281561447')
 print('positive one-edge graph sum',Decimal(lo.numerator)/Decimal(lo.denominator),Decimal(hi.numerator)/Decimal(hi.denominator),flush=True)
