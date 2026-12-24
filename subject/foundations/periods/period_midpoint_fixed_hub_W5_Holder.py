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
assert len(out)==71 and finger=='accba660eca09bf6029c7aa2ff89d8d48c9e989431ed86c2520ccfd0ff80e4b9'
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

N=159
assert (N+1)**12<=2**(N+1) and (N+2)**12<=2*(N+1)**12
err=F(4,2**(N//2))
@lru_cache(None)
def series(w):
 if not w:return (F(1),)+(F(0),)*N
 B=series(w[1:]);a=w[0]
 assert not a or a in (-1,1,2)
 R=[F(0)]*(N+1)
 if a==0:
  assert not B[0]
  for n in range(1,N+1):R[n]=B[n]/n
 else:
  c=F(1,2) if a==2 else F(1)
  rho=F(1,2) if a==2 else F(a)
  T=F(0)
  for n in range(1,N+1):
   T=rho*T+c*B[n-1]
   R[n]=T/n
 return tuple(R)
@lru_cache(None)
def half(w):
 if not w:return F(1),F(1)
 s=sum(c/2**n for n,c in enumerate(series(w)))
 return s-err,s+err
@lru_cache(None)
def at1(w):
 lo=hi=F(0)
 inv={0:1,1:0,-1:2}
 for k in range(len(w)+1):
  a,b=half(tuple(inv[i] for i in w[:k][::-1]))
  c,d=half(w[k:])
  Q=(a*c,a*d,b*c,b*d);lo+=min(Q);hi+=max(Q)
 return lo,hi
def interval(A):
 lo=hi=F(0)
 for w,c in A.items():
  x,y=at1(w)
  lo+=c*(x if c>=0 else y);hi+=c*(y if c>=0 else x)
 return lo,hi
from decimal import Decimal,localcontext
with localcontext() as ctx:
 ctx.prec=36
 for label,A in [('period',out),('D1',J)]:
  a,b=interval(A)
  print('ENCLOSURE',label,Decimal(a.numerator)/Decimal(a.denominator),Decimal(b.numerator)/Decimal(b.denominator),flush=True)
