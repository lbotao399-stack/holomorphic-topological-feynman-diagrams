#!/usr/bin/env python3
"""Offline exact modular cross-check for all three nonsingle weight-15 primitive directions."""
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

 E={3:make_ell(3,{(0,0,1):1,(0,1,1):1}),7:make_ell(7,low_cols(7,[(7,),(2,5),(2,2,3)])),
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

 def C(ix,p,q,r):
    asc=hw(ix)[::-1]
    return (sum(c*two(rem,q) for c,rem in cut(asc,r))
           -sum(c*two(rem,r) for c,rem in cut(asc,q))
           -sum(c*(two(rem,r)-two(rem,q)) for c,rem in cut(asc,p))) % P0
 return C

import json,types
R=types.ModuleType('R')
exec("from collections import Counter\nfrom fractions import Fraction as F\nfrom functools import lru_cache\nfrom math import comb\nfrom itertools import combinations\ne=(((),()),0,0)\ndef trm(w=(),v=(),p=0,k=0,c=1):return {((w,v),p,k):c}\ndef add(*es):\n z=Counter()\n for e in es:z.update(e)\n return {k:v for k,v in z.items() if v}\ndef scale(e,c):return {k:c*v for k,v in e.items() if c*v}\n@lru_cache(5000)\ndef small_sh(a,b):return _sh(a,b)\ndef bsh(a,b):\n return small_sh(a,b) if len(a)+len(b)<=12 else _sh(a,b)\ndef _sh(a,b):\n if not a or not b:return ((a+b,1),)\n if len(a)<len(b):return bsh(b,a)\n out=Counter()\n if len(b)<=2:\n  L=len(a)+len(b)\n  for where in combinations(range(L),len(b)):\n   i=j=0;x=[]\n   for k in range(L):\n    if j<len(b) and k==where[j]:x.append(b[j]);j+=1\n    else:x.append(a[i]);i+=1\n   out[tuple(x)]+=1\n else:\n  for t,c in bsh(a[1:],b):out[(a[0],)+t]+=c\n  for t,c in bsh(a,b[1:]):out[(b[0],)+t]+=c\n return tuple(out.items())\ndef pmul(a,b):\n out=Counter()\n for ((u,v),p,k),c in a.items():\n  for ((s,t),q,l),d in b.items():\n   for w,g in bsh(u,s):\n    for x,h in bsh(v,t):out[(w,x),p+q,k+l]+=c*d*g*h\n return {k:v for k,v in out.items() if v}\ndef ordinary_basis(w):\n out=[];last=-1\n for i,a in enumerate(w):\n  if a:out.append(i-last);last=i\n assert last==len(w)-1\n return tuple(out)\n@lru_cache(1500)\ndef reg_shuffle(w):\n if not w:return (((),1),)\n if w[0]==1:\n  n=0\n  while n<len(w) and w[n]==1:n+=1\n  out=Counter()\n  for j in range(n+1):\n   for t,c in bsh((1,)*j,w[j:]):out[t]+=(-1)**j*c\n  ans=Counter()\n  for t,c in out.items():\n   if c:\n    assert t[0]!=1\n    for r,d in reg_shuffle(t):ans[r]+=c*d\n  return tuple((t,c) for t,c in ans.items() if c)\n if w[-1]==0:\n  n=0\n  while n<len(w) and w[-n-1]==0:n+=1\n  out=Counter()\n  for j in range(n+1):\n   for t,c in bsh(w[:len(w)-j],(0,)*j):out[t]+=(-1)**j*c\n  assert all(not c or (t[-1] and not t[0]) for t,c in out.items())\n  return tuple((t,c) for t,c in out.items() if c)\n return ((w,1),)\n@lru_cache(maxsize=25000)\ndef small_st(a,b):return _st(a,b)\ndef bst(a,b):\n return small_st(a,b) if len(a)+len(b)<=7 else _st(a,b)\ndef _st(a,b):\n if not a or not b:return ((a+b,1),)\n out=Counter()\n for t,c in bst(a[1:],b):out[(a[0],)+t]+=c\n for t,c in bst(a,b[1:]):out[(b[0],)+t]+=c\n for t,c in bst(a[1:],b[1:]):out[(a[0]+b[0],)+t]+=c\n return tuple(out.items())\n@lru_cache(None)\ndef reg_st(w):\n if not w:return (((),F(1)),)\n if w[0]!=1:return ((w,F(1)),)\n if w==(1,):return ()\n X=dict(bst((1,),w[1:]));n=X.pop(w);out=Counter()\n for a,c in X.items():\n  for u,d in reg_st(a):out[u]-=F(c,n)*d\n return tuple((x,c) for x,c in out.items() if c)\n\n@lru_cache(None)\ndef compositions(n):\n if n==0:return ((),)\n return tuple((j,)+t for j in range(1,n+1) for t in compositions(n-j))\n@lru_cache(45000)\ndef mellin(w):\n if not w:return (((1,(),()),1),)\n if not any(w):\n   out=Counter();s=(-1)**len(w)\n   for v in compositions(len(w)):\n       out[1,v,()]+=s\n       out[1+v[0],v[1:],()]+=s\n   return tuple((k,c) for k,c in out.items() if c)\n if w[0]==1:\n   return tuple(((p+1,a,z),c) for (p,a,z),c in mellin(w[1:]))\n out=Counter()\n for (p,a,z),c in mellin(w[1:]):\n   for v,e in reg_st((p,)+a):\n       out[1,(),tuple(sorted(z+(v,)))]+=c*e\n   out[1,(p,)+a,z]-=c\n   out[1+p,a,z]-=c\n return tuple((k,c) for k,c in out.items() if c)\ndef degrees(invariant):\n    if isinstance(invariant,tuple):return invariant\n    return {'I2':(1,0),'I3':(0,1),'1':(0,0)}[invariant]\n\ndef mono(u=(0,0,0),v=(0,0,0),p=0,k=0,c=1):\n return {u+v+(p,k):c}\ndef smul(a,b):\n out=Counter()\n for u,c in a.items():\n  for v,d in b.items():out[tuple(x+y for x,y in zip(u,v))]+=c*d\n return {k:v for k,v in out.items() if v}\ndef square_polynomial(m,invariant):\n l=mono(u=(1,0,0));h=mono(v=(1,0,0))\n L=mono(u=(0,1,0));M=mono(v=(0,1,0))\n Lit=mono(u=(0,0,1));Liu=mono(v=(0,0,1))\n eta=mono(p=1)\n X=add(l,scale(h,-1))\n Y=add(L,M,scale(h,-1),eta)\n I2=add(smul(X,X),scale(smul(X,Y),-1),smul(Y,Y))\n I3=smul(smul(add(X,Y),add(scale(X,2),scale(Y,-1))),add(X,scale(Y,-2)))\n PA=mono()\n p2,p3=degrees(invariant)\n assert p2>=0 and p3>=0\n for _ in range(p2):PA=smul(PA,I2)\n for _ in range(p3):PA=smul(PA,I3)\n R=add(scale(Lit,2),scale(Liu,2),smul(l,h),smul(X,add(L,scale(M,-1))),scale(smul(eta,add(l,h)),-1))\n for i in range(m):PA=smul(PA,R)\n Q=Counter()\n for v,c in PA.items():\n    a,b,j,k=v[:3],v[3:6],v[6],v[7]\n    if j%2:Q[min(a,b),max(a,b),k+(j-1)//2]+=c*(-6)**((j-1)//2)\n return {k:c for k,c in Q.items() if c}\n@lru_cache(130)\ndef monowords(a,b,c):\n if a+b+c==0:return (((),1),)\n w=(1,) if a else (0,) if b else (1,0)\n B=monowords(a-(a>0),b-(a==0 and b>0),c-(a==0 and b==0))\n out=Counter()\n for v,d in B:\n  for t,e in bsh(v,w):out[t]+=d*e*(-1 if a else 1)\n return tuple((w,c) for w,c in out.items() if c)\n@lru_cache(None)\ndef monomellin(t):\n out=Counter()\n for w,c in monowords(*t):\n  for state,d in mellin(w):out[state]+=c*d\n return tuple((s,c) for s,c in out.items() if c)\n\n@lru_cache(3000)\ndef small_pmellin(w):return _pmellin(w)\ndef pmellin(w):\n return small_pmellin(w) if len(w)<=12 else _pmellin(w)\ndef _pmellin(w):\n \"\"\"K_N ordinary harmonic state modulo explicit zeta factors only.\"\"\"\n if not w:return (((1,()),1),)\n if not any(w):\n   out=Counter();s=(-1)**len(w)\n   for v in compositions(len(w)):\n      out[(1,v)]+=s\n      out[(1+v[0],v[1:])]+=s\n   return tuple(out.items())\n if w[0]==1:return tuple(((p+1,a),c) for (p,a),c in pmellin(w[1:]))\n out=Counter()\n for (p,a),c in pmellin(w[1:]):\n   out[(1,(p,)+a)]-=c\n   out[(1+p,a)]-=c\n return tuple((k,c) for k,c in out.items() if c)\n\n@lru_cache(130)\ndef pmonomellin(t):\n out=Counter()\n for w,c in monowords(*t):\n  for (p,a),d in pmellin(w):out[(p,a)]+=c*d\n return tuple((t,c) for t,c in out.items() if c)\n\n\n@lru_cache(7)\ndef logword(r,s,t):\n if not (r+s+t):return (((),1),)\n if r:\n    P=logword(r-1,s,t);g=(((1,0),2),((0,1),-2))\n elif s:\n    P=logword(r,s-1,t);g=(((1,),-1),)\n else:\n    P=logword(r,s,t-1);g=(((1,),-1),((0,),-2))\n R=Counter()\n for w,c in P:\n    for q,d in g:\n        for v,k in bsh(w,q):R[v]+=c*d*k\n return tuple((w,c) for w,c in R.items() if c)\n\n@lru_cache(7)\ndef logmellin(r,s,t):\n C=Counter()\n for w,c in logword(r,s,t):\n    for v,d in pmellin(w):C[v]+=c*d\n return tuple((v,c) for v,c in C.items() if c)\n\n\ndef sparse_mul(A,B):\n C=Counter()\n for u,c in A.items():\n  for v,d in B.items():C[tuple(x+y for x,y in zip(u,v))]+=c*d\n return {k:c for k,c in C.items() if c}\ndef B201_fast():\n m=6; den=2**(m+2)\n B={(0,1,0,0):1,(0,0,0,1):1};X={(1,0,0,0):1,(0,0,1,0):-1}\n BB=sparse_mul(B,B);XX=sparse_mul(X,X)\n A=Counter({k:3*c for k,c in BB.items()});A.update({k:-9*c for k,c in XX.items()})\n D=Counter({k:9*c for k,c in XX.items()});D.update({k:-c for k,c in BB.items()})\n G={k:-2*m*c for k,c in sparse_mul(sparse_mul(B,D),{(1,0,0,0):1}).items()}\n from math import factorial\n V=Counter()\n for N,E in ((m,A),(m-1,G)):\n  for r in range(N+1):\n   for l in range(N-r+1):\n    for u in range(N-r-l+1):\n     v=N-r-l-u\n     c=factorial(N)//(factorial(r)*factorial(l)*factorial(u)*factorial(v))\n     for (h,i,j,k),d in E.items():\n      x,y=(r,u+h,v+i),(l,v+j,u+k)\n      V[min(x,y),max(x,y)]+=c*d\n W=Counter()\n for i,((a,b),c) in enumerate(V.items(),1):\n  if c:\n   for (p,u),g in logmellin(*a):\n    for (q,v),h in logmellin(*b):\n     for w,f in bst(u,v):W[(p+q-1,)+w]+=c*g*h*f\n  if i%100==0:print('B201 primitive sectors',i,len(V),flush=True)\n return {k:F(c,den) for k,c in W.items() if c}\n",R.__dict__)
W=ordinary([((-1,0,0,-1,7,0,0),'1')])
V=ordinary([((-1,0,-1,0,6,2,0),'1'),((-1,0,-1,0,6,1,1),'-1'),((-1,0,-1,0,6,0,2),'1')])
def dig(v):return hashlib.sha256(json.dumps([(k,str(c)) for k,c in sorted(v.items())],separators=(',',':')).encode()).hexdigest()
assert (len(W),dig(W),len(V),dig(V))==(872,'5faf99309d922ac4ead87762d0c1b9e97e088f59c63213129781edcff09d067f',766,'bcc091efb9faa6386717c4ee5ea9678cd0eb867ffc74fc3950e30e00ef8a78a0')
C=take_nested()
B=R.B201_fast()
assert all(c.denominator%P0 and sum(w)==15 for w,c in B.items())
assert len(B)==9744 and dig(B)=='b25c7f8af28d99bf139d94aa4431236c78f4e8836aa4a919807dc742dd9e7b28'
print('B201 single-factor words',len(B),dig(B),flush=True)
A=[]
for p,q,r in [(3,3,9),(3,5,7),(5,3,7)]:
 assert C((15,),p,q,r)==0
 assert sum(c*C(w,p,q,r) for w,c in st((p,),(r,q)).items())%P0==0
 row=[]
 for T in [W,V,B]:
  val=sum(c.numerator*pow(c.denominator,-1,P0)*C(w,p,q,r) for w,c in T.items())%P0
  row.append(val)
 A.append(row)
 print('W15 coaction row',p,q,r,row,flush=True)
from sympy import Matrix
det=int(Matrix(A).det())%P0
print('W15 modular determinant',det,flush=True)

assert A==[[1048320,84241920,518336513],[2101397887,2118073087,765596414],[2124259327,2054586367,910852094]] and det==622948684
