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
def take_nested():
 from array import array
 def enc(w):
    v=0
    for x in w:v=(v<<1)+x
    return v
 def reverse(k,r):
    v=0
    for i in range(r):v=(v<<1)|((k>>i)&1)
    return v

 def make_ell(r,D0):
    known={enc(k):F(c) for k,c in D0.items()}; mask=(1<<r)-1
    @lru_cache(None)
    def ell(k):
        if (k>>(r-1)) or not(k&1):
            ins=int(bool(k>>(r-1)));v=k&((1<<(r-1))-1) if ins else k>>1
            c=F(0);mult=0
            for t in range(r):
               bit=1<<t
               u=((v>>t)<<(t+1))+(bit if ins else 0)+(v&(bit-1))
               if u==k:mult+=1
               else:c+=ell(u)
            return -c/mult
        return known[k] if k in known else known[mask ^ reverse(k,r)]
    return ell

 E={3:make_ell(3,{(0,0,1):1,(0,1,1):1}),7:make_ell(7,low_cols(7,[(7,),(2,5),(2,2,3)])),11:make_ell(11,eleven()),
     5:make_ell(5,low_cols(5,[(5,),(2,3)])),
     9:make_ell(9,low_cols(9,[(9,),(2,7),(2,2,5),(2,2,2,3),(3,3,3)]))}

 import numpy as np
 from math import lcm
 vals={}
 for r,f in E.items():
   L=[f(k) for k in range(1<<r)];D=lcm(*(c.denominator for c in L))
   vals[r]=np.array([int(c*D) for c in L],dtype=np.int64)
   print('Exact coaction scale',r,D,int(np.max(np.abs(vals[r]))),flush=True)
 @lru_cache(None)
 def rev(r):
   if not r:return np.array([0],dtype=np.int64)
   v=rev(r-1);return np.concatenate([2*v,2*v+1])
 @lru_cache(65)
 def seq(ss):
   if len(ss)==1:return vals[ss[0]]
   w=sum(ss); r=ss[0];P=seq(ss[1:]);A=vals[r];Q=rev(r)
   x=np.arange(1<<w,dtype=np.int64);C=np.zeros_like(x)
   for lo in range(w-r+1):
    l=((x>>(lo+r))&1) if lo+r<w else 1
    b=((x>>(lo-1))&1) if lo else 0
    s=(x>>lo)&((1<<r)-1)
    y=((x>>(lo+r))<<lo)|(x&((1<<lo)-1))
    c=np.where(l>b,A[s],np.where(l<b,-A[Q[s]],0))
    assert (int(np.max(np.abs(A)))*int(np.max(np.abs(P)))*(w-r+1))<2**60
    C+=c*P[y]
   return C
 @lru_cache(6)
 def vector(comb):
   out=np.zeros(1<<17,dtype=np.int64)
   for t,c in comb:
    u=seq(t)
    assert int(np.max(np.abs(out)))+abs(c)*int(np.max(np.abs(u)))<2**61
    out+=c*u
   return out
 def C(ix,comb):
    word=0
    for p in ix:word=(word<<p)|1
    return int(vector(tuple(comb.items()))[word])
 C.clear=lambda:None

 return C

def ad(a,B):
 Z=Counter()
 for w,c in B.items():Z[(a,)+w]+=c;Z[w+(a,)]-=c
 return {w:c for w,c in Z.items() if c}
def br(*a):
 B={(a[-1],):1}
 for k in reversed(a[:-1]): B=ad(k,B)
 return {w[::-1]:c for w,c in B.items()}

R=[br(3,3,11),br(3,5,9),br(5,3,9),br(7,3,7),br(5,5,7),br(3,3,3,3,5)]
C=take_nested()
for T in R:assert C((17,),T)==0 and sum(c*C(w,T) for w,c in st((3,5),(9,)).items())==0
from sympy import Matrix
from hashlib import sha256
import json
M=[];keep=[];allcols=[]
for n in (8,6,4,2):
 d=16-2*n
 for q in range(d+1):
    p=d-q
    V=master(n,p,q,False)
    assert all(w[0]>=2 and sum(w)==17 for w in V)
    z=[sum(c*C(w,f) for w,c in V.items()) for f in R]
    dh=sha256(json.dumps([(w,str(c)) for w,c in sorted(V.items())],separators=(',',':')).encode()).hexdigest()
    phi=[F(-429,8371784),F(1310,1046473),F(115830,723112843),F(-405,8371784),F(-164430,723112843),F(1)]
    assert sum(x*y for x,y in zip(z,phi))==0,(n,p,q)
    allcols.append((n,p,q,len(V),dh,z))
    if Matrix(M+[z]).rank()>len(M):
       M.append(z);keep.append(allcols[-1]);print('Exact W17 retained',keep[-1],flush=True)
    else:print('Exact W17 dependent',(n,p,q),flush=True)
print('Exact W17 rank',len(M),keep,flush=True)

assert len(M)==5 and len(allcols)==28
z=[C((2,1,14),r) for r in R]
assert z==[61440,2304,3456,2048,256,0]
assert sum(x*y for x,y in zip(z,phi))==F(138240,1046473)
assert Matrix(M+[z]).det()==-83634615958499387492043967931734643923691938800205824000000000
