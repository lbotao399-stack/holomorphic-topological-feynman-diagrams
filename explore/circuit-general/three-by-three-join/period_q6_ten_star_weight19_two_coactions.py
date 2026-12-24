#!/usr/bin/env python3
"""Independent weight-19 coaction determinant. Optional authenticated weight-13 asset argv[1]."""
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

import bz2,re,subprocess,hashlib,sys
from concurrent.futures import ThreadPoolExecutor
P0=2147483647
def download(n,sz):
 U=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def get(a):
   b=min(a+899999,sz-1)
   v=subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','60','-r',f'{a}-{b}',U])
   assert len(v)==b-a+1
   return v
 with ThreadPoolExecutor(max_workers=4) as T:return b''.join(T.map(get,range(0,sz,900000)))
def cols(weight):
 sz,h={15:(534198,'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747'),13:(54172,'2e5ed925b29cb9c5dadf87a7055e57ad8875d49d48c4c491e5374b20f6ad304c')}[weight]
 raw=download(weight,sz) if len(sys.argv)==1 else open(sys.argv[1],'rb').read()
 assert len(raw)==sz and hashlib.sha256(raw).hexdigest()==h
 col=f'z{weight}'.encode(); poly=re.compile(rb'([+-]?)(?:(\d+(?:/\d+)?)\*)?'+col+rb'$')
 D={}
 for m in re.finditer(rb'Fill mzv\d+\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
   k=tuple(map(int,m[1].split(b','))); c=F(0)
   for ts in re.findall(rb'[+-]?[^+-]+',m[2].translate(None,b' \n\t\r'+bytes((92,)))):
     q=poly.fullmatch(ts)
     if q:
       assert not c
       c=F(q[2].decode()) if q[2] else F(1)
       if q[1]==b'-':c=-c
   D[k]=c
 return D
def hw(ix):return tuple(a for n in ix for a in (0,)*(n-1)+(1,))
def hoff(n):
 if n==0:yield ()
 for r in (2,3):
   if r<=n:
     for tail in hoff(n-r):yield (r,)+tail
def projection(weight):
 cols0=cols(weight)
 def exact(ix):
   w=hw(ix)
   return cols0[w if w in cols0 else tuple(1-x for x in w[::-1])]
 assert exact((weight,))==1
 for j in range(2,weight//2+1):
   for a in hoff(j):
     for b in hoff(weight-j):
       assert not sum(c*exact(ix) for ix,c in st(a,b).items())
 D={}
 for w,c in cols0.items():
   assert c.denominator%P0
   D[w]=c.numerator*pow(c.denominator,-1,P0)%P0
 del cols0
 print('Authenticated and exact indecomposable coordinate checked',weight,len(D),flush=True)
 return D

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
   for j,d in st(i,(n,)).items():R[j]+=c*d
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
   R[enc(a)]=c.numerator*pow(c.denominator,-1,P0)%P0
 print('Exact low-weight indecomposable coordinate',n,len(R),flush=True)
 return R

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
    known={enc(k):c for k,c in D0.items()}
    cache=array('I',[P0])*(1<<r)
    mask=(1<<r)-1
    inv={k:pow(k,-1,P0) for k in range(1,r+1)}
    def ell(k):
        got=cache[k]
        if got!=P0:return got
        if (k>>(r-1)) or not (k&1):
            ins=int(bool(k>>(r-1)))
            v=k&((1<<(r-1))-1) if ins else k>>1
            c=0;mult=0
            for t in range(r):
               bit=1<<t
               u=((v>>t)<<(t+1))+(bit if ins else 0)+(v&(bit-1))
               if u==k:mult+=1
               else:c+=ell(u)
            val=(-c*inv[mult])%P0
        else:
            val=known[k] if k in known else known[mask ^ reverse(k,r)]
        cache[k]=val
        return val
    return ell

 E={3:make_ell(3,{(0,0,1):1,(0,1,1):1}),13:make_ell(13,projection(13)),
     5:make_ell(5,low_cols(5,[(5,),(2,3)])),
     9:make_ell(9,low_cols(9,[(9,),(2,7),(2,2,5),(2,2,2,3),(3,3,3)]))}
 def cut(asc,r):
    full=(0,)+asc+(1,)
    for j in range(len(asc)-r+1):
       a,b=full[j],full[j+r+1]
       if a==b:continue
       seg=asc[j:j+r]
       c=E[r](enc(seg[::-1])) if a==0 else -E[r](enc(seg))
       if c:yield c,asc[:j]+asc[j+r:]
 @lru_cache(65536)
 def two(asc,r):
    return sum(a*E[len(rem)](enc(rem[::-1])) for a,rem in cut(asc,r)) % P0
 def C(ix,p,q):
    asc=hw(ix)[::-1]
    return (sum(c*(two(rem,p)-2*two(rem,q)) for c,rem in cut(asc,p))
           +sum(c*two(rem,p) for c,rem in cut(asc,q))) % P0
 return C

import json
W=ordinary([((-1,0,0,-1,9,0,0),'1')])
V=ordinary([((-1,0,-1,0,8,2,0),'1'),((-1,0,-1,0,8,1,1),'-1'),((-1,0,-1,0,8,0,2),'1')])
def dig(v):return hashlib.sha256(json.dumps([(k,str(c)) for k,c in sorted(v.items())],separators=(',',':')).encode()).hexdigest()
pin=(len(W),dig(W),len(V),dig(V))
assert pin==(12430,'9f4b6fd2cc80bbc83b440955576552e9341eeb5993f49a1d7753c38fadc5eac6',10568,'4ed8533d3214e4009f7dcefb9f97981698e02548288e29da9d805e6e9db00208')
print(pin,flush=True)
C=take_nested()
A=[]
for p,q in [(3,13),(5,9)]:
 assert C((19,),p,q)==0
 assert sum(c*C(w,p,q) for w,c in st((p,),(q,p)).items())%P0==0
 row=[]
 for P in [W,V]:
  val=sum(c.numerator*pow(c.denominator,-1,P0)*C(w,p,q) for w,c in P.items())%P0
  row.append(val)
 A.append(row)
 print('W19 coaction row',p,q,row,flush=True)
det=(A[0][0]*A[1][1]-A[0][1]*A[1][0])%P0
print('W19 modular minor',det,flush=True)

assert A==[[1229386559,1873980343],[717258703,807337901]] and det==888487663

