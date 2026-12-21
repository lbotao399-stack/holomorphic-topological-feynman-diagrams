#!/usr/bin/env python3
"""Exact midpoint-marked strict master via single-valued level-two associators."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import product
W=5
L=(-1,0,1)
@lru_cache(None)
def sh(a,b):
 if not a or not b:return {a+b:1}
 C=Counter()
 for w,c in sh(a[1:],b).items():C[(a[0],)+w]+=c
 for w,c in sh(a,b[1:]).items():C[(b[0],)+w]+=c
 return dict(C)
def p_add(A,B,s=1):
 for w,c in B.items():
  z=A.get(w,0)+c*s
  if z:A[w]=z
  else:A.pop(w,None)
def p_mul(A,B):
 C=Counter()
 for a,c in A.items():
  for b,d in B.items():
   for w,e in sh(a,b).items():C[w]+=c*d*e
 return {w:c for w,c in C.items() if c}
P={():F(1)}
ONE={():P}
def add(A,B,s=1):
 R={w:dict(c) for w,c in A.items()}
 for w,c in B.items():p_add(R.setdefault(w,{}),c,s)
 return {w:c for w,c in R.items() if c}
def mul(A,B):
 R={}
 for a,c in A.items():
  for b,d in B.items():
   if len(a)+len(b)<=W:p_add(R.setdefault(a+b,{}),p_mul(c,d))
 return {w:c for w,c in R.items() if c}
def antipode(A):
 return {w[::-1]:{x:(-1)**len(w)*c for x,c in p.items()} for w,p in A.items()}
@lru_cache(None)
def endpoint(w):
 if not w:return P
 if w[0]==1:
  U=dict(sh((1,),w[1:]));n=U.pop(w)
 elif w[-1]==0:
  U=dict(sh(w[:-1],(0,)));n=U.pop(w)
 else:return {w:F(1)}
 out={}
 for x,c in U.items():p_add(out,endpoint(x),F(-c,n))
 return out
def cut(A,k):return {w:c for w,c in A.items() if len(w)<=k}
def reverse(A):return {w[::-1]:c for w,c in A.items()}
def subst(A,X,cap):
 R={():A[()]} if () in A else {}
 for b in L:
  T={w[1:]:c for w,c in A.items() if w and w[0]==b and len(w)<=cap}
  if not T:continue
  U=subst(T,X,cap-1)
  for a,p in X[b].items():
   for w,c in U.items():
    if len(a)+len(w)<=cap:p_add(R.setdefault(a+w,{}),p_mul(p,c))
 return {w:c for w,c in R.items() if c}

Zp={w:c for n in range(W+1) for w in product(L,repeat=n) if (c:=endpoint(w))}
Zm={tuple(-x for x in w):{t:(-1)**sum(x!=0 for x in w)*c for t,c in p.items()} for w,p in Zp.items()}
Z={1:Zp,-1:Zm}
X={x:{(x,):P} for x in L}
S={1:ONE,-1:ONE}
for cap in range(1,W+1):
 Y={0:X[0]}
 for a in (-1,1):
  z=cut(S[a],cap-1)
  Y[a]=cut(mul(mul(antipode(z),X[a]),z),cap)
 S={a:cut(mul(cut(Z[a],cap),subst(reverse(Z[a]),Y,cap)),cap) for a in (-1,1)}
 print('SV endpoint capacity',cap,[len(S[a]) for a in (-1,1)],flush=True)

phi={0:add(add(X[1],X[-1],-1),X[0],-1),1:X[1],-1:X[-1]}
C=mul(subst(antipode(S[1]),phi,W),S[1])
# Numerator F = -L_{1,-1} + L_{-1,1} + 2 log 2 (L_1+L_-1).
G={(1,-1):{():F(-1)},(-1,1):P,(1,):{(-1,):F(2)},(-1,):{(-1,):F(2)}}
out={}
for a,c in G.items():
 for b,d in G.items():
  for w,s in sh(a,b).items():
   p_add(out,p_mul(p_mul(c,d),C.get((0,)+w,{})),s)
assert out and all(len(w)==5 and w[0]!=1 and w[-1]!=0 for w in out)
from hashlib import sha256
import json
finger=sha256(json.dumps([(w,str(c)) for w,c in sorted(out.items())],separators=(',',':')).encode()).hexdigest()
print('midpoint master exact',len(out),finger,flush=True)
# Weight-one ramification cut: convergent HPL words have path order right-to-left.
def cut1(A):
 C=Counter()
 for w,b in A.items():
  u=(1,)+w+(0,)
  for i,a in enumerate(w):
   x,z=u[i],u[i+2]
   if x==z:continue
   # dlog |(x-a)/(z-a)| with normalized endpoint tangents.
   k=int(abs(x-a)==2)-int(abs(z-a)==2)
   if a==1:k=-k
   if k:
    for v,c in endpoint(w[:i]+w[i+1:]).items():C[v]+=b*k*c
 return {w:c for w,c in C.items() if c}
J=cut1(out)
print('D1 exact',len(J),flush=True)


# Exact weight-3 primitive lower column over the real level-two alphabet.
# Dlog path reversal and all relations here are in the quotient by products.
from sympy import Matrix
from math import prod
def clr(w):
 n=0;es=[];idx=[];s=1;prev=1
 for a in w:
  n+=1
  if a:
   es.append(a*prev);prev=a;s*=a;idx.append(n);n=0
 assert n==0
 return tuple(zip(idx,es)),s
def dec(i):
 prev=1;sgn=1;out=[]
 for n,c in i:
  a=c*prev;prev=a;sgn*=a
  out.extend([0]*(n-1)+[a])
 return tuple(out),sgn
@lru_cache(None)
def st(A,B):
 if not A or not B:return {A+B:1}
 C=Counter()
 for w,c in st(A[1:],B).items():C[(A[0],)+w]+=c
 for w,c in st(A,B[1:]).items():C[(B[0],)+w]+=c
 n,s=A[0];m,t=B[0]
 for w,c in st(A[1:],B[1:]).items():C[((n+m,s*t),)+w]+=c
 return dict(C)
words=sorted(w for w in product(L,repeat=3) if w[0]!=1 and w[-1]!=0)
A=[];b=[]
def row(U,v=0):
 R={}
 for w,c in U.items():p_add(R,endpoint(w),c)
 A.append([R.get(w,0) for w in words]);b.append(v)
for a in L:
 for B in product(L,repeat=2):
  row(sh((a,),B))
# All convergent colored quasi-shuffle products in weights 1 and 2.
for B in product(L,repeat=2):
 if B[0]==1 or B[-1]==0: continue
 x,s=clr((-1,));y,t=clr(B);U=Counter()
 for z,c in st(x,y).items():
  w,r=dec(z);U[w]+=c*s*t*r
 row(U)
# Shuffle-regularized Möbius endpoint duality modulo lower products.
# t->(1-t)/(1+t), with reversal of path.
zmap={0:{(1,):-1,(-1,):-1},1:{(0,):-1,(-1,):1},-1:{(-1,):-1}}
for w in product(L,repeat=3):
 U=Counter({w:1})
 for a,b0,c in product(*(zmap[i].items() for i in w[::-1])):
  U[a[0]+b0[0]+c[0]]+=a[1]*b0[1]*c[1]
 row(U)
# Ordinary t->t^2 pullback.
for w in product((0,1),repeat=3):
 if w[0]==1 or w[-1]==0:continue
 U=Counter({w:1})
 maps={0:{(0,):2},1:{(1,):1,(-1,):-1}}
 for a,b0,c in product(*(maps[i].items() for i in w)):
  U[a[0]+b0[0]+c[0]]-=a[1]*b0[1]*c[1]
 row(U)
row({(0,0,1):1},1)
try:
 C,Pm=Matrix(A).gauss_jordan_solve(Matrix(b))
except Exception as e:
 print('EDS inconsistency',e,flush=True);raise
print('Euler weight3 column solved',len(words),Pm,dict(zip(words,C)),flush=True)
assert not Pm.rows
def ell3(w,a):
 if not a:return F(0)
 s=1
 if a<0:
  s=(-1)**sum(x!=0 for x in w);w=tuple(-x for x in w)
 return s*sum(c*F(str(C[words.index(t)])) for t,c in endpoint(w).items())
J3={}
for w,c in out.items():
 a=(1,)+w+(0,)
 for i in range(len(w)-2):
  z,t=a[i],a[i+4]
  if z!=t:
   d=ell3(w[i:i+3],z)-ell3(w[i:i+3],t)
   p_add(J3,endpoint(w[:i]+w[i+3:]),c*d)
assert J3=={(-1,-1):F(112)} and cut1(cut1(J3))=={():F(112)}
print("D3 primitive",J3,"D1 squared after D3",cut1(cut1(J3)),flush=True)
