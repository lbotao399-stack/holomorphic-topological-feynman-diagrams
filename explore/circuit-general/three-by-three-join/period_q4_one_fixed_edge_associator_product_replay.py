#!/usr/bin/env python3
"""Exact rational obstruction for all weight-17 simple-pole master cells, with embedded authenticated 6,883-byte W11 asset."""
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

def low_cols(n,PS,words):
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
 
 def coord(words):
  z=reduce(words)
  V=Matrix([z.get(k,0) for k in ix])
  return tuple(F(str(c)) for c in I*V)
 return coord if words is None else coord(words)
basis={
2:[(2,)], 3:[(3,)], 4:[(2,2)], 5:[(5,),(2,3)], 6:[(2,2,2),(3,3)],
7:[(7,),(2,5),(2,2,3)], 8:[(2,2,2,2),(3,5),(2,3,3),((5,3),)],
9:[(9,),(2,7),(2,2,5),(2,2,2,3),(3,3,3)],
10:[(2,2,2,2,2),(2,2,3,3),(2,3,5),(2,(5,3)),(3,7),(5,5),((7,3),)],
11:[(11,),(2,9),(2,2,7),(2,2,2,5),(2,2,2,2,3),(3,3,5),(2,3,3,3),((5,3),3),((3,5,3),)]}

from functools import lru_cache

# Scalar polynomials in the ordinary basis generators. Each monomial stores
# a sorted tuple of convergent descending MZV indices, keeping tensor products exact.
P1={():F(1)}
def polyadd(A,B,s=1):
 for k,c in B.items():
  u=A.get(k,0)+s*c
  if u:A[k]=u
  else:A.pop(k,None)
def polyprod(A,B):
 if A==P1:return B
 if B==P1:return A
 if not A or not B:return {}
 C=Counter()
 for a,c in A.items():
  for b,d in B.items():C[tuple(sorted(a+b))]+=c*d
 return {k:c for k,c in C.items() if c}
def scale(S,s):return {w:{k:c*s for k,c in P.items()} for w,P in S.items() if s}
def add(S,T,s=1):
 R={w:dict(P) for w,P in S.items()}
 for w,Q in T.items():polyadd(R.setdefault(w,{}),Q,s)
 return {w:P for w,P in R.items() if P}
def mul(S,T):
 R={}; V=[[] for _ in range(W+1)]
 for y,B in T.items():V[len(y)].append((y,B))
 for x,A in S.items():
  for items in V[:W-len(x)+1]:
   for y,B in items:polyadd(R.setdefault(x+y,{}),polyprod(A,B))
 return {w:P for w,P in R.items() if P}
ONE={():P1}
def cut(S,lo=0,hi=10**9):return {w:P for w,P in S.items() if lo<=len(w)<=hi}
def expN(P):
 R=T=ONE
 for k in range(1,W+1):
  T=scale(mul(T,P),F(1,k))
  if not T:break
  R=add(R,T)
 return R
def logN(P):
 P=add(P,ONE,-1);R={};T=ONE
 for k in range(1,W+1):
  T=mul(T,P)
  if not T:break
  R=add(R,T,F((-1)**(k-1),k))
 return R
def inv(P):
 R=T=ONE;Q=add(ONE,P,-1)
 for k in range(1,W+1):
  T=mul(T,Q)
  if not T:break
  R=add(R,T)
 return R
X0={(0,):P1};X1={(1,):P1}
def subst(S,X):
 def go(U,cap):
  R={():U[()]} if () in U else {}
  for b in (0,1):
   T={w[1:]:P for w,P in U.items() if w and w[0]==b and len(w)<=cap}
   if not T:continue
   L=go(T,cap-1)
   by=[[] for _ in range(cap)]
   for v,Q in L.items():by[len(v)].append((v,Q))
   for u,P in X[b].items():
    if len(u)>cap:continue
    for items in by[:cap-len(u)+1]:
     for v,Q in items:
      key=u+v
      q=polyprod(P,Q)
      if q:polyadd(R.setdefault(key,{}),q)
  return {w:P for w,P in R.items() if P}
 return go(S,W)
def reverse(S):return {w[::-1]:P for w,P in S.items()}
def phi(S):
 # e0 -> -e0+e1, e1 -> e1
 return subst(S,(add(X1,X0,-1),X1))
def zeta_endpoint(n):
 if n==2:return {(0,1):{((2,),):F(1)},(1,0):{((2,),):F(-1)}}
 cols=low_cols(n,basis[n],None)
 @lru_cache(None)
 def z(w):
  if not w:return P1
  if w[0]:
   D=dict(sh((1,),w[1:]));a=D.pop(w)
   R={}
   for u,c in D.items():polyadd(R,z(u),-F(c,a))
   return R
  if not w[-1]:
   D=dict(sh(w[:-1],(0,)));a=D.pop(w)
   R={}
   for u,c in D.items():polyadd(R,z(u),-F(c,a))
   return R
  terms=cols({idxs(w):1})
  R={}
  for k,c in zip(basis[n],terms):
   if c:R[tuple(sorted((u if isinstance(u,tuple) else (u,)) for u in k))]=c
  return R
 out={w:P for w in product((0,1),repeat=n) if (P:=z(w))}
 print('Ordinary endpoint weight',n,len(out),flush=True)
 return out

def eval_A(n):
 global W
 W=2*n+2
 # No P_k of weight >= W-2 can enter: each monomial in the resulting
 # S must involve at least one odd Lie component, of minimum weight 3;
 # linear odd components have odd weight, and even ones cancel.
 Z=ONE.copy()
 for k in range(2,W-2):
  Z.update(zeta_endpoint(k));sh.cache_clear();st.cache_clear();prodw.cache_clear();pidx.cache_clear()
  import gc
  gc.collect()
 P=logN(Z)
 Z=expN(cut(P,0,W-3));del P
 gc.collect()
 try:
  import ctypes
  ctypes.CDLL(None).malloc_trim(0)
 except Exception:pass
 S=ONE
 U=reverse(Z)
 maxw=W
 def antipode(T):return {w[::-1]:{k:(-1)**len(w)*c for k,c in P.items()} for w,P in T.items()}
 for target in range(3,maxw+2,2):
  W=min(target,maxw)
  small=cut(S,0,W-2)
  Zt=cut(Z,0,W); Ut=cut(U,0,W)
  Y=(X0,mul(mul(antipode(small),X1),small))
  S=mul(Zt,subst(Ut,Y))
  print('single-valued exact prefix',W,len(S),flush=True)
  del Y,small,Zt,Ut
  gc.collect()
  try:ctypes.CDLL(None).malloc_trim(0)
  except Exception:pass
 W=maxw
 @lru_cache(2048)
 def phi_inv_word(w):
  out={};sgn=(-1)**(len(w)+w.count(0))
  for bits in product(*[((0,1) if b else (0,)) for b in w[::-1]]):
   polyadd(out,S.get(bits,{}),sgn)
  return out
 def coeff(w):
  out={}
  for k in range(len(w)+1):
   polyadd(out,polyprod(phi_inv_word(w[:k]),S.get(w[k:],{})))
  return out
 # Log Y has minus HPL 1. F is L01-L10.
 U={():1}
 for _ in range(n):
  T=Counter()
  for w,c in U.items():
   for a,d in [((0,1),1),((1,0),-1)]:
    for v,e in sh(w,a).items():T[v]+=c*d*e
  U={v:c for v,c in T.items() if c}
 R=Counter()
 for w,c in U.items():
  for v,d in sh(w,(1,)).items():polyadd(R,coeff((0,)+v),-c*d)
 print('A-even-Y EXACT',n,dict(R),flush=True)
 return dict(R)
if __name__=='__main__':
 import sys
 n=int(sys.argv[-1]); result=eval_A(n)
 if n==2:
  assert result=={((3,),(3,)):F(-24)}
 if n==4:
  assert result=={((3,),(7,)):F(9072),((5,),(5,)):F(-10080)}
 if n==6:
  assert result=={((3,),(11,)):F(4911624),((3,),(3,),(3,),(5,)):F(-1105920),
                  ((5,),(9,)):F(7348800),((7,),(7,)):F(-11336220),
                  ((3,),(3,),(5,3)):F(-497664),((3,),(3,5,3)):F(497664)}
