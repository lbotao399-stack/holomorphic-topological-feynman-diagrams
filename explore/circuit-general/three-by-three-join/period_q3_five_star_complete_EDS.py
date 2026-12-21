#!/usr/bin/env python3
"""Table-free exact EDS and Mellin reduction of the complete q=3 five-star scalar."""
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
 
 V=Matrix([reduce(words).get(k,0) for k in ix])
 return tuple(F(str(c)) for c in I*V)
RAW=[((-1, 0, -1, 0, 0, 0, 1), '1/14'), ((-1, 0, -1, 0, 0, 0, 2), '365/378'), ((-1, 0, -1, 0, 0, 0, 3), '-2219/1620'), ((-1, 0, -1, 0, 0, 0, 4), '46/567'), ((-1, 0, -1, 0, 0, 0, 5), '37/567'), ((-1, 0, -1, 0, 0, 1, 0), '1/14'), ((-1, 0, -1, 0, 0, 1, 1), '-178/945'), ((-1, 0, -1, 0, 0, 1, 2), '3274/945'), ((-1, 0, -1, 0, 0, 1, 3), '-92/567'), ((-1, 0, -1, 0, 0, 1, 4), '-509/2835'), ((-1, 0, -1, 0, 0, 2, 0), '365/378'), ((-1, 0, -1, 0, 0, 2, 1), '-946/315'), ((-1, 0, -1, 0, 0, 2, 2), '-257/810'), ((-1, 0, -1, 0, 0, 2, 3), '2167/11340'), ((-1, 0, -1, 0, 0, 3, 0), '1783/2268'), ((-1, 0, -1, 0, 0, 3, 2), '-241/11340'), ((-1, 0, -1, 0, 2, 0, 0), '257/810'), ((-1, 0, -1, 0, 2, 0, 1), '-2797/11340'), ((-1, 0, -1, 0, 2, 0, 2), '-18/35'), ((-1, 0, -1, 0, 2, 0, 3), '-32/105'), ((-1, 0, -1, 0, 2, 1, 0), '241/3780'), ((-1, 0, -1, 0, 2, 1, 2), '-32/105'), ((-1, 0, -1, 0, 2, 1, 3), '1/9'), ((-1, 0, -1, 0, 2, 2, 2), '-1/9'), ((-1, 0, -1, 0, 4, 0, 0), '1/54'), ((-1, 0, 0, -1, 0, 0, 1), '-1/7'), ((-1, 0, 0, -1, 0, 0, 2), '-365/189'), ((-1, 0, 0, -1, 0, 0, 3), '1103/1890'), ((-1, 0, 0, -1, 0, 0, 4), '83/84'), ((-1, 0, 0, -1, 0, 1, 1), '178/945'), ((-1, 0, 0, -1, 0, 1, 2), '-436/945'), ((-1, 0, 0, -1, 0, 1, 3), '-2333/567'), ((-1, 0, 0, -1, 0, 1, 4), '-46/2835'), ((-1, 0, 0, -1, 0, 2, 2), '39973/11340'), ((-1, 0, 0, -1, 0, 2, 3), '-223/5670'), ((-1, 0, 0, -1, 1, 0, 2), '1756/945'), ((-1, 0, 0, -1, 1, 0, 3), '184/2835'), ((-1, 0, 0, -1, 1, 1, 1), '-1756/945'), ((-1, 0, 0, -1, 1, 1, 2), '-184/2835'), ((-1, 0, 0, -1, 1, 1, 3), '-4/35'), ((-1, 0, 0, -1, 1, 2, 2), '4/35'), ((-1, 0, 0, -1, 2, 0, 0), '-257/810'), ((-1, 0, 0, -1, 2, 0, 1), '1037/5670'), ((-1, 0, 0, -1, 2, 0, 2), '6/35'), ((-1, 0, 0, -1, 2, 1, 1), '12/35'), ((-1, 0, 0, -1, 2, 1, 2), '64/105'), ((-1, 0, 0, -1, 3, 0, 0), '-16/105'), ((-1, 0, 0, -1, 3, 0, 1), '-128/315'), ((-1, 0, 0, -1, 3, 1, 1), '1/9'), ((-1, 0, 0, -1, 4, 0, 0), '-1/36')]
from types import ModuleType
u=ModuleType("branch")
exec("from collections import Counter\nfrom fractions import Fraction as F\nfrom functools import lru_cache\nfrom math import comb\nfrom itertools import combinations\ne=(((),()),0,0)\ndef trm(w=(),v=(),p=0,k=0,c=1):return {((w,v),p,k):c}\ndef add(*es):\n z=Counter()\n for e in es:z.update(e)\n return {k:v for k,v in z.items() if v}\ndef scale(e,c):return {k:c*v for k,v in e.items() if c*v}\n@lru_cache(None)\ndef sh(a,b):\n if not a or not b:return ((a+b,1),)\n if len(a)<len(b):return sh(b,a)\n out=Counter()\n if len(b)<=2:\n  L=len(a)+len(b)\n  for where in combinations(range(L),len(b)):\n   i=j=0;x=[]\n   for k in range(L):\n    if j<len(b) and k==where[j]:x.append(b[j]);j+=1\n    else:x.append(a[i]);i+=1\n   out[tuple(x)]+=1\n else:\n  for t,c in sh(a[1:],b):out[(a[0],)+t]+=c\n  for t,c in sh(a,b[1:]):out[(b[0],)+t]+=c\n return tuple(out.items())\ndef pmul(a,b):\n out=Counter()\n for ((u,v),p,k),c in a.items():\n  for ((s,t),q,l),d in b.items():\n   for w,g in sh(u,s):\n    for x,h in sh(v,t):out[(w,x),p+q,k+l]+=c*d*g*h\n return {k:v for k,v in out.items() if v}\ndef ordinary_basis(w):\n out=[];last=-1\n for i,a in enumerate(w):\n  if a:out.append(i-last);last=i\n assert last==len(w)-1\n return tuple(out)\n@lru_cache(None)\ndef reg_shuffle(w):\n if not w:return (((),1),)\n if w[0]==1:\n  n=0\n  while n<len(w) and w[n]==1:n+=1\n  out=Counter()\n  for j in range(n+1):\n   for t,c in sh((1,)*j,w[j:]):out[t]+=(-1)**j*c\n  ans=Counter()\n  for t,c in out.items():\n   if c:\n    assert t[0]!=1\n    for r,d in reg_shuffle(t):ans[r]+=c*d\n  return tuple((t,c) for t,c in ans.items() if c)\n if w[-1]==0:\n  n=0\n  while n<len(w) and w[-n-1]==0:n+=1\n  out=Counter()\n  for j in range(n+1):\n   for t,c in sh(w[:len(w)-j],(0,)*j):out[t]+=(-1)**j*c\n  assert all(not c or (t[-1] and not t[0]) for t,c in out.items())\n  return tuple((t,c) for t,c in out.items() if c)\n return ((w,1),)\n@lru_cache(None)\ndef mellin(w):\n if not w:return (((1,(),()),1),)\n out=Counter()\n if w[0]==0:\n  for v,c in reg_shuffle(w):\n   if c:out[(1,(),(ordinary_basis(v),))]+=c\n  for (p,a,z),c in mellin(w[1:]):out[(p+1,a,z)]-=c\n else:\n  for (p,a,z),c in mellin(w[1:]):\n   out[(1,(p,)+a,z)]+=c\n   out[(p+1,a,z)]+=c\n return tuple((k,c) for k,c in out.items() if c)\n@lru_cache(maxsize=200000)\ndef st(a,b):\n if not a or not b:return ((a+b,1),)\n out=Counter()\n for t,c in st(a[1:],b):out[(a[0],)+t]+=c\n for t,c in st(a,b[1:]):out[(b[0],)+t]+=c\n for t,c in st(a[1:],b[1:]):out[(a[0]+b[0],)+t]+=c\n return tuple(out.items())\n@lru_cache(None)\ndef reg_st(w):\n if not w:return (((),F(1)),)\n if w[0]!=1:return ((w,F(1)),)\n if w==(1,):return ()\n X=dict(st((1,),w[1:]));n=X.pop(w);out=Counter()\n for a,c in X.items():\n  for u,d in reg_st(a):out[u]-=F(c,n)*d\n return tuple((x,c) for x,c in out.items() if c)\ndef degrees(invariant):\n    if isinstance(invariant,tuple):return invariant\n    return {'I2':(1,0),'I3':(0,1),'1':(0,0)}[invariant]\n\ndef mono(u=(0,0,0),v=(0,0,0),p=0,k=0,c=1):\n return {u+v+(p,k):c}\ndef smul(a,b):\n out=Counter()\n for u,c in a.items():\n  for v,d in b.items():out[tuple(x+y for x,y in zip(u,v))]+=c*d\n return {k:v for k,v in out.items() if v}\ndef square_polynomial(m,invariant):\n l=mono(u=(1,0,0));h=mono(v=(1,0,0))\n L=mono(u=(0,1,0));M=mono(v=(0,1,0))\n Lit=mono(u=(0,0,1));Liu=mono(v=(0,0,1))\n eta=mono(p=1)\n X=add(l,scale(h,-1))\n Y=add(L,M,scale(h,-1),eta)\n I2=add(smul(X,X),scale(smul(X,Y),-1),smul(Y,Y))\n I3=smul(smul(add(X,Y),add(scale(X,2),scale(Y,-1))),add(X,scale(Y,-2)))\n PA=mono()\n p2,p3=degrees(invariant)\n assert p2>=0 and p3>=0\n for _ in range(p2):PA=smul(PA,I2)\n for _ in range(p3):PA=smul(PA,I3)\n R=add(scale(Lit,2),scale(Liu,2),mono(k=1,c=-4),smul(l,h),smul(X,add(L,scale(M,-1))),scale(smul(eta,add(l,h)),-1))\n for i in range(m):PA=smul(PA,R)\n Q=Counter()\n for v,c in PA.items():\n    a,b,j,k=v[:3],v[3:6],v[6],v[7]\n    if j%2:Q[min(a,b),max(a,b),k+(j-1)//2]+=c*(-6)**((j-1)//2)\n return {k:c for k,c in Q.items() if c}\n@lru_cache(None)\ndef monowords(a,b,c):\n if a+b+c==0:return (((),1),)\n w=(0,) if a else (1,) if b else (0,1)\n B=monowords(a-(a>0),b-(a==0 and b>0),c-(a==0 and b==0))\n out=Counter()\n for v,d in B:\n  for t,e in sh(v,w):out[t]+=d*e*(-1 if not a and b else 1)\n return tuple((w,c) for w,c in out.items() if c)\n@lru_cache(None)\ndef monomellin(t):\n out=Counter()\n for w,c in monowords(*t):\n  for state,d in mellin(w):out[state]+=c*d\n return tuple((s,c) for s,c in out.items() if c)\ndef products(m,invariant):\n from math import factorial\n p2,p3=degrees(invariant)\n totalweight=2*m+2*p2+3*p3\n den=factorial(totalweight)\n C=square_polynomial(m,invariant)\n aux=Counter()\n print('separated square polynomial supports',len(C),flush=True)\n for (a,b,k),c in C.items():\n  pow2=((2,),)*k\n  U=monomellin(a); V=monomellin(b)\n  for (p,u,g),d in U:\n   for (q,v,h),e in V:\n    ee=c*d*e\n    z=tuple(sorted(g+h+pow2))\n    pre=p+q-1\n    for w,f in st(u,v):aux[(pre,)+w,z]+=ee*f\n print('cutoff expansion supports',sum(bool(v) for v in aux.values()),flush=True)\n out=Counter()\n for (w,t),v in aux.items():\n  if not v:continue\n  for z,c in reg_st(w):\n   cc=c*den\n   assert cc.denominator==1\n   out[tuple(sorted(t+(z,)))]+=v*cc.numerator\n result={k:F(c,2*den) for k,c in out.items() if c}\n assert all(all(w and w[0]>=2 for w in t) and sum(map(sum,t))==totalweight for t in result)\n return result\ndef ordinary_vector(P):\n out=Counter()\n for t,c in P.items():\n  a={():c}\n  for z in t:\n   b=Counter()\n   for v,d in a.items():\n    for u,e in st(v,z):b[u]+=d*e\n   a=b\n  out.update(a)\n return {k:c for k,c in out.items() if c}\n",u.__dict__)
P=u.ordinary_vector(u.products(4,'1'))
assert len(P)>0 and all(sum(w)==8 and w[0]>=2 for w in P)
v=Counter(P)
v[(5,3)]+=F(6912,5);v[(8,)]+=F(-16704,5)
for w,c in st((3,),(5,)).items():v[w]+=2592*c
assert low_cols(8,[(2,2,2,2),(3,5),(2,3,3),((5,3),)],v)==(0,0,0,0)
O=Counter(ordinary(RAW))
for w,c in P.items():O[w]+=F(-71,945)*c
basis={
2:[(2,)], 3:[(3,)], 4:[(2,2)], 5:[(5,),(2,3)], 6:[(2,2,2),(3,3)],
7:[(7,),(2,5),(2,2,3)], 8:[(2,2,2,2),(3,5),(2,3,3),((5,3),)],
9:[(9,),(2,7),(2,2,5),(2,2,2,3),(3,3,3)]}
assert min(O)>=(2,)
result={}
for w in range(2,10):
 words={k:c for k,c in O.items() if sum(k)==w and c}
 if not words:continue
 cs=low_cols(w,basis[w],words)
 for term,c in zip(basis[w],cs):
  if c:result[term]=c
assert result=={(3,):F(122,35),(5,):F(-152,35),(2,2,2,2):F(-1054208,30625),
 (3,5):F(6816,35),((5,3),):F(18176,175),(9,):F(52,9)}
print('All exact complete q3 coefficients:',result,flush=True)
