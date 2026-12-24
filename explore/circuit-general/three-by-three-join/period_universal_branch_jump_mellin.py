from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from itertools import combinations
e=(((),()),0,0)
def trm(w=(),v=(),p=0,k=0,c=1):return {((w,v),p,k):c}
def add(*es):
 z=Counter()
 for e in es:z.update(e)
 return {k:v for k,v in z.items() if v}
def scale(e,c):return {k:c*v for k,v in e.items() if c*v}
@lru_cache(None)
def sh(a,b):
 if not a or not b:return ((a+b,1),)
 if len(a)<len(b):return sh(b,a)
 out=Counter()
 if len(b)<=2:
  L=len(a)+len(b)
  for where in combinations(range(L),len(b)):
   i=j=0;x=[]
   for k in range(L):
    if j<len(b) and k==where[j]:x.append(b[j]);j+=1
    else:x.append(a[i]);i+=1
   out[tuple(x)]+=1
 else:
  for t,c in sh(a[1:],b):out[(a[0],)+t]+=c
  for t,c in sh(a,b[1:]):out[(b[0],)+t]+=c
 return tuple(out.items())
def pmul(a,b):
 out=Counter()
 for ((u,v),p,k),c in a.items():
  for ((s,t),q,l),d in b.items():
   for w,g in sh(u,s):
    for x,h in sh(v,t):out[(w,x),p+q,k+l]+=c*d*g*h
 return {k:v for k,v in out.items() if v}
def ordinary_basis(w):
 out=[];last=-1
 for i,a in enumerate(w):
  if a:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(None)
def reg_shuffle(w):
 if not w:return (((),1),)
 if w[0]==1:
  n=0
  while n<len(w) and w[n]==1:n+=1
  out=Counter()
  for j in range(n+1):
   for t,c in sh((1,)*j,w[j:]):out[t]+=(-1)**j*c
  ans=Counter()
  for t,c in out.items():
   if c:
    assert t[0]!=1
    for r,d in reg_shuffle(t):ans[r]+=c*d
  return tuple((t,c) for t,c in ans.items() if c)
 if w[-1]==0:
  n=0
  while n<len(w) and w[-n-1]==0:n+=1
  out=Counter()
  for j in range(n+1):
   for t,c in sh(w[:len(w)-j],(0,)*j):out[t]+=(-1)**j*c
  assert all(not c or (t[-1] and not t[0]) for t,c in out.items())
  return tuple((t,c) for t,c in out.items() if c)
 return ((w,1),)
@lru_cache(None)
def mellin(w):
 if not w:return (((1,(),()),1),)
 out=Counter()
 if w[0]==0:
  for v,c in reg_shuffle(w):
   if c:out[(1,(),(ordinary_basis(v),))]+=c
  for (p,a,z),c in mellin(w[1:]):out[(p+1,a,z)]-=c
 else:
  for (p,a,z),c in mellin(w[1:]):
   out[(1,(p,)+a,z)]+=c
   out[(p+1,a,z)]+=c
 return tuple((k,c) for k,c in out.items() if c)
@lru_cache(maxsize=200000)
def st(a,b):
 if not a or not b:return ((a+b,1),)
 out=Counter()
 for t,c in st(a[1:],b):out[(a[0],)+t]+=c
 for t,c in st(a,b[1:]):out[(b[0],)+t]+=c
 for t,c in st(a[1:],b[1:]):out[(a[0]+b[0],)+t]+=c
 return tuple(out.items())
@lru_cache(None)
def reg_st(w):
 if not w:return (((),F(1)),)
 if w[0]!=1:return ((w,F(1)),)
 if w==(1,):return ()
 X=dict(st((1,),w[1:]));n=X.pop(w);out=Counter()
 for a,c in X.items():
  for u,d in reg_st(a):out[u]-=F(c,n)*d
 return tuple((x,c) for x,c in out.items() if c)
def degrees(invariant):
    if isinstance(invariant,tuple):return invariant
    return {'I2':(1,0),'I3':(0,1),'1':(0,0)}[invariant]

def mono(u=(0,0,0),v=(0,0,0),p=0,k=0,c=1):
 return {u+v+(p,k):c}
def smul(a,b):
 out=Counter()
 for u,c in a.items():
  for v,d in b.items():out[tuple(x+y for x,y in zip(u,v))]+=c*d
 return {k:v for k,v in out.items() if v}
def square_polynomial(m,invariant):
 l=mono(u=(1,0,0));h=mono(v=(1,0,0))
 L=mono(u=(0,1,0));M=mono(v=(0,1,0))
 Lit=mono(u=(0,0,1));Liu=mono(v=(0,0,1))
 eta=mono(p=1)
 X=add(l,scale(h,-1))
 Y=add(L,M,scale(h,-1),eta)
 I2=add(smul(X,X),scale(smul(X,Y),-1),smul(Y,Y))
 I3=smul(smul(add(X,Y),add(scale(X,2),scale(Y,-1))),add(X,scale(Y,-2)))
 PA=mono()
 p2,p3=degrees(invariant)
 assert p2>=0 and p3>=0
 for _ in range(p2):PA=smul(PA,I2)
 for _ in range(p3):PA=smul(PA,I3)
 R=add(scale(Lit,2),scale(Liu,2),mono(k=1,c=-4),smul(l,h),smul(X,add(L,scale(M,-1))),scale(smul(eta,add(l,h)),-1))
 for i in range(m):PA=smul(PA,R)
 Q=Counter()
 for v,c in PA.items():
    a,b,j,k=v[:3],v[3:6],v[6],v[7]
    if j%2:Q[min(a,b),max(a,b),k+(j-1)//2]+=c*(-6)**((j-1)//2)
 return {k:c for k,c in Q.items() if c}
@lru_cache(None)
def monowords(a,b,c):
 if a+b+c==0:return (((),1),)
 w=(0,) if a else (1,) if b else (0,1)
 B=monowords(a-(a>0),b-(a==0 and b>0),c-(a==0 and b==0))
 out=Counter()
 for v,d in B:
  for t,e in sh(v,w):out[t]+=d*e*(-1 if not a and b else 1)
 return tuple((w,c) for w,c in out.items() if c)
@lru_cache(None)
def monomellin(t):
 out=Counter()
 for w,c in monowords(*t):
  for state,d in mellin(w):out[state]+=c*d
 return tuple((s,c) for s,c in out.items() if c)
def products(m,invariant):
 from math import factorial
 p2,p3=degrees(invariant)
 totalweight=2*m+2*p2+3*p3
 den=factorial(totalweight)
 C=square_polynomial(m,invariant)
 aux=Counter()
 print('separated square polynomial supports',len(C),flush=True)
 for (a,b,k),c in C.items():
  pow2=((2,),)*k
  U=monomellin(a); V=monomellin(b)
  for (p,u,g),d in U:
   for (q,v,h),e in V:
    ee=c*d*e
    z=tuple(sorted(g+h+pow2))
    pre=p+q-1
    for w,f in st(u,v):aux[(pre,)+w,z]+=ee*f
 print('cutoff expansion supports',sum(bool(v) for v in aux.values()),flush=True)
 out=Counter()
 for (w,t),v in aux.items():
  if not v:continue
  for z,c in reg_st(w):
   cc=c*den
   assert cc.denominator==1
   out[tuple(sorted(t+(z,)))]+=v*cc.numerator
 result={k:F(c,2*den) for k,c in out.items() if c}
 assert all(all(w and w[0]>=2 for w in t) and sum(map(sum,t))==totalweight for t in result)
 return result
def ordinary_vector(P):
 out=Counter()
 for t,c in P.items():
  a={():c}
  for z in t:
   b=Counter()
   for v,d in a.items():
    for u,e in st(v,z):b[u]+=d*e
   a=b
  out.update(a)
 return {k:c for k,c in out.items() if c}
