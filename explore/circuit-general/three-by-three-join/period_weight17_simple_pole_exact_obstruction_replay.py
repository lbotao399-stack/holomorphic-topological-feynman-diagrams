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

def low_cols(n,PS):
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
   c=F(str((I*Matrix([reduce({a:1}).get(k,0) for k in ix]))[0]))
   R[enc(a)]=c
 print('Exact low-weight indecomposable coordinate',n,len(R),flush=True)
 return R


def eleven():
 import base64,bz2,re
 raw=base64.b64decode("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")
 assert hashlib.sha256(raw).hexdigest()=='e04871a5322d8566af5b7ab5ecf4fc1dc2c8c58676f81f7a630b42a9754b4439'
 D={}
 pat=re.compile(rb'([+-]?)(?:(\d+(?:/\d+)?)\*)?z11$')
 for m in re.finditer(rb'Fill mzv11\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
  w=tuple(map(int,m[1].split(b',')));c=F(0)
  for ts in re.findall(rb'[+-]?[^+-]+',m[2].translate(None,b' \n\t\r'+bytes((92,)))):
   z=pat.fullmatch(ts)
   if z:c=(F(z[2].decode()) if z[2] else F(1))*(-1 if z[1]==b'-' else 1)
  D[w]=c
 def val(a):
  w=enc(a)
  return D[w if w in D else tuple(1-i for i in w[::-1])]
 def H(n):
  if n==0:yield ()
  for p in (2,3):
   if p<=n:
    for v in H(n-p):yield (p,)+v
 assert val((11,))==1
 for j in range(2,6):
  for a in H(j):
   for b in H(11-j):assert sum(c*val(w) for w,c in st(a,b).items())==0
 print('Authenticated W11 exact primitive projection',len(D),flush=True)
 return D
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
