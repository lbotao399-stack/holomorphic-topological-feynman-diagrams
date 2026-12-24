#!/usr/bin/env python3
"""Exact rational obstruction for all weight-17 simple-pole master cells, with table-free exact W11 EDS."""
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

import hashlib
from concurrent.futures import ThreadPoolExecutor
P0=2147483647
def hw(ix):return tuple(a for n in ix for a in (0,)*(n-1)+(1,))
from itertools import product
def enc(a):return tuple(x for k in a for x in (0,)*(k-1)+(1,))
def adm(k):
 for x in product((0,1),repeat=k-2):yield idxs((0,)+x+(1,))
def ds(a,b):
 d=Counter({idxs(w):c for w,c in sh(enc(a),enc(b)).items()})
 d.subtract(st(a,b))
 d={i:c for i,c in d.items() if c}
 assert all(i[0]>=2 for i in d)
 return d
def mulU(*xs):
 H={():1}
 for n in xs:
  R=Counter()
  for i,c in H.items():
   for j,d in st(i,n if isinstance(n,tuple) else (n,)).items():R[j]+=c*d
  H=R
 return H

def low_cols(n,PS,target=None):
 B={}
 def reduce(D):
  D={a:F(c) for a,c in D.items() if c}
  for a,(p,C) in B.items():
   if a not in D:continue
   h=D[a]/p
   for b,c in C.items():
    D[b]=D.get(b,0)-h*c
    if not D[b]:del D[b]
  return D
 def add(D):
  D=reduce(D)
  if D:
   a=min(D);B[a]=(D[a],D)
 for a in adm(n):
  b=idxs(tuple(1-x for x in enc(a)[::-1]))
  if b!=a:add({a:1,b:-1})
 for a in adm(n-1):add(ds((1,),a))
 for k in range(2,n//2+1):
  for a in adm(k):
   for b in adm(n-k):add(ds(a,b))
 assert len(B)==2**(n-2)-len(PS)
 from sympy import Matrix
 T=[reduce(mulU(*x)) for x in PS]
 ix=sorted({a for V in T for a in V})
 M=Matrix([[V.get(a,0) for V in T] for a in ix])
 assert M.rows==M.cols
 I=M.inv()
 R={}
 for a in adm(n):
   w=I*Matrix([reduce({a:1}).get(k,0) for k in ix])
   c=F(str(w[0] if target is None else sum(x*y for x,y in zip(w,target))))
   R[enc(a)]=c
 print('Exact low-weight indecomposable coordinate',n,len(R),flush=True)
 return R


def eleven():
 # In this basis D_11 is the functional vanishing on all seven products
 # and on zeta(3,5,3) - (299/2) zeta(11). The normalized primitive direction
 # can be defined by this formula without assuming a FORM-coordinate convention.
 PS=[(11,),(2,9),(2,2,7),(2,2,2,5),(2,2,2,2,3),(3,3,5),(2,3,3,3),
     ((5,3),3),((3,5,3),)]
 L=low_cols(11,PS,[1,0,0,0,0,0,0,0,F(299,2)])
 from itertools import product
 def H(n):
  if n==0:yield ()
  for k in (2,3):
   if k<=n:
    for a in H(n-k):yield (k,)+a
 for k in range(2,6):
  for a in H(k):
   for b in H(11-k):
    assert sum(c*L[enc(m)] for m,c in st(a,b).items())==0
 assert L[enc((11,))]==1
 print('Exact W11 product annihilation',len(L),flush=True)
 return L

basis11=[(11,),(2,9),(2,2,7),(2,2,2,5),(2,2,2,2,3),(3,3,5),(2,3,3,3),
        ((5,3),3),((3,5,3),)]
# Use one exact EDS elimination for both weight-11 directions.
def vector_lower(n,PS):
 B={}
 def reduce(D):
  D={a:F(c) for a,c in D.items() if c}
  for a,(p,C) in B.items():
   if a not in D:continue
   h=D[a]/p
   for b,c in C.items():
    D[b]=D.get(b,0)-h*c
    if not D[b]:del D[b]
  return D
 def add(D):
  D=reduce(D)
  if D:
   a=min(D);B[a]=(D[a],D)
 for a in adm(n):
  b=idxs(tuple(1-x for x in enc(a)[::-1]))
  if b!=a:add({a:1,b:-1})
 for a in adm(n-1):add(ds((1,),a))
 for k in range(2,n//2+1):
  for a in adm(k):
   for b in adm(n-k):add(ds(a,b))
 assert len(B)==2**(n-2)-len(PS)
 from sympy import Matrix
 T=[reduce(mulU(*x)) for x in PS]
 ix=sorted({a for V in T for a in V})
 I=Matrix([[V.get(a,0) for V in T] for a in ix]).inv()
 R=[{},{}]
 for a in adm(n):
  q=reduce({a:1});v=I*Matrix([q.get(k,0) for k in ix])
  R[0][enc(a)]=F(str(v[0]));R[1][enc(a)]=F(str(v[-1]))
 return R
D11a,D11b=vector_lower(11,basis11)
E={(3,0):{(0,0,1):F(1),(0,1,1):F(1)},(11,0):D11a,(11,1):D11b,
   (5,0):low_cols(5,[(5,),(2,3)]),
   (7,0):low_cols(7,[(7,),(2,5),(2,2,3)]),
   (9,0):low_cols(9,[(9,),(2,7),(2,2,5),(2,2,2,3),(3,3,3)])}
from itertools import product
def H(n):
 if n==0:yield ()
 for k in (2,3):
  if k<=n:
   for v in H(n-k):yield (k,)+v
for D in (D11a,D11b):
 for k in range(2,6):
  for x in H(k):
   for y in H(11-k):
    assert sum(c*D[enc(w)] for w,c in st(x,y).items())==0
assert D11a[enc((11,))]==1 and D11a[enc((3,5,3))]==0
assert D11b[enc((11,))]==0 and D11b[enc((3,5,3))]==1
print('Exact cut input through W11 complete',flush=True)
@lru_cache(None)
def ell(w,key):
 if w[0]:
  D=dict(sh((1,),w[1:]));a=D.pop(w)
  return -sum(c*ell(t,key) for t,c in D.items())/a
 if not w[-1]:
  D=dict(sh(w[:-1],(0,)));a=D.pop(w)
  return -sum(c*ell(t,key) for t,c in D.items())/a
 return E[key][w]
def desc(w,seq):
 if not seq:
  assert not w
  return F(1)
 a,*tail=seq
 k=a[0];w0=(1,)+w+(0,)
 out=F(0)
 for i in range(len(w)-k+1):
  x,y=w0[i],w0[i+k+1]
  if x==y:continue
  q=w[i:i+k]
  c=ell(q if x>y else q[::-1],a)*(1 if x>y else -1)
  if c:out+=c*D(w[:i]+w[i+k:],tuple(tail))
 return out
D=lru_cache(None)(desc)
def var(w,*seq):return D(enc(w),tuple((k,0) if isinstance(k,int) else k for k in seq))
cuts=[(3,11),(3,(11,1)),(5,9),(7,7),(3,3,3,5)]
def image(P):return [sum(c*var(w,*T) for w,c in P.items()) for T in cuts]
from sympy import Matrix
SV=Counter({(3,5,3):F(2)})
SV.subtract({w:2*c for w,c in st((3,),(5,3)).items()})
SV.subtract({w:10*c for w,c in mulU(3,3,5).items()})
V=Counter()
for a,c in SV.items():
 for b,d in st((3,),a).items():V[b]+=c*d
B=[mulU(3,11),V,mulU(5,9),mulU(7,7),mulU(3,3,3,5)]
M=Matrix([image(P) for P in B]).T
Q=master(6,0,1,False)
v=Matrix(image(Q))
assert M.det()!=0 and M[:4,:]==Matrix([[1,0,0,0,0],[0,2,0,0,0],[0,0,1,0,0],[0,0,0,2,0]])
coef=M.inv()*v
assert coef==Matrix([4911624,248832,7348800,-11336220,1382400])
print('Exact coaction matrix',M,flush=True)
print('Exact A6[Y] coaction coordinates',v,coef.T,flush=True)
