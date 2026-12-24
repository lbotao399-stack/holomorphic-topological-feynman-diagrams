#!/usr/bin/env python3
"""Independent unit-symbol-only midpoint/reciprocal-mark arithmetic replay.

No ordinary Euler/Goncharov endpoint word is carried through the
associator: evaluate its full weight-one symbol at the input instead.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
W=5
E='m0p' # noncommutative KZ letters attached to (-1,0,A)
# Ordinary endpoint letters ordered by their real locations.
AOrd='anbop' # (-A,-1,-1/A,0,1)
dist={('a','n'):{'W':1},('a','b'):{'W':1,'V':1,'U':-1},
      ('a','o'):{'U':1},('a','p'):{'V':1},
      ('n','b'):{'W':1,'U':-1},('n','o'):{},('n','p'):{'D':1},
      ('b','o'):{'U':-1},('b','p'):{'V':1,'U':-1},('o','p'):{}}
def unit(a,b):
 if a==b:return {}
 if AOrd.index(a)>AOrd.index(b):a,b=b,a
 return dist[a,b]

def acc(dst,src,k=1):
 for key,c in src.items():
  r=dst.get(key,0)+k*c
  if r:dst[key]=r
  else:dst.pop(key,None)
@lru_cache(None)
def symbol_path(w):
 # This is path order, not the descending HPL encoding.
 if not w:return {'':1}
 R={}
 if w[-1]=='p' or w[0]=='o':
  for a,c in regularize_outer(w[::-1]).items():acc(R,symbol_path(a[::-1]),c)
  return R
 z='o'+w+'p'
 for k,a in enumerate(w):
  U=dict(unit(z[k+2],a));acc(U,unit(z[k],a),-1)
  if not U:continue
  sign=-1 if a=='p' else 1
  for h,c in U.items():
   acc(R,{h+b:d for b,d in symbol_path(w[:k]+w[k+1:]).items()},sign*c)
 return R

@lru_cache(None)
def sh(a,b):
 if not a or not b:return {a+b:1}
 R={}
 acc(R,{a[0]+w:c for w,c in sh(a[1:],b).items()})
 acc(R,{b[0]+w:c for w,c in sh(a,b[1:]).items()})
 return R
@lru_cache(None)
def regularize_outer(w):
 if not w:return {'':1}
 if w[0]=='p':
  R=dict(sh('p',w[1:]))
 elif w[-1]=='o':
  R=dict(sh(w[:-1],'o'))
 else:return {w:1}
 m=R.pop(w);S={}
 from fractions import Fraction
 for a,c in R.items():acc(S,regularize_outer(a),-Fraction(c,m))
 return S
def product_symbol(A,B):
 R={}
 for a,c in A.items():
  for b,d in B.items():
   acc(R,sh(a,b),c*d)
 return R

one={'':1};I={'':one}
def add(A,B,s=1):
 R={w:dict(c) for w,c in A.items()}
 for w,c in B.items():acc(R.setdefault(w,{}),c,s)
 return {w:c for w,c in R.items() if c}
def times(A,B,n=W):
 C={}
 for a,c in A.items():
  for b,d in B.items():
   if len(a)+len(b)<=n:acc(C.setdefault(a+b,{}),product_symbol(c,d))
 return {w:c for w,c in C.items() if c}
def take(A,n):return {w:c for w,c in A.items() if len(w)<=n}
def change(A,X,n):
 def horner(T,k):
  R={'':T['']} if '' in T else {}
  for a in E:
   B={w[1:]:c for w,c in T.items() if w.startswith(a) and len(w)<=k}
   if B:R=add(R,times(X[a],horner(B,k-1),k))
  return R
 return horner(A,n)
def rev(A):return {w[::-1]:c for w,c in A.items()}
def anti(A):return {w[::-1]:{s:(-1)**len(w)*n for s,n in c.items()} for w,c in A.items()}
X={a:{a:one} for a in E}

def ordinary_endpoint(recip,plus):
 # Independent ordinary paths assembled directly in their traversal order.
 if plus:
  mp={'m':'a' if recip else 'b','0':'o','p':'p'}
 else:
  mp={'m':'p','0':'o','p':'b' if recip else 'a'}
 T={}
 for n in range(W+1):
  for seq in product(E,repeat=n):
   w=''.join(seq)
   # Convert the KZ/outer-letter order to path order before reading cuts.
   c=symbol_path(''.join(mp[a] for a in w[::-1]))
   if c:T[w]={z:(1 if plus else (-1)**(n-w.count('0')))*k for z,k in c.items()}
 if plus:
  T=times(T,{'0'*n:{'U'*n:(-1 if recip else 1)**n} for n in range(W+1)})
 return T

def single_endpoints(recip):
 Z={a:ordinary_endpoint(recip,a=='p') for a in 'mp'}
 Y={a:X[a] for a in E}
 S={a:I for a in 'mp'}
 for n in range(1,W+1):
  for a in 'mp':
   S[a]=times(take(Z[a],n),change(rev(take(Z[a],n)),Y,n),n)
  for a in 'mp':
   g=take(S[a],n)
   Y[a]=times(times(anti(g),X[a],n+1),g,n+1)
 return S

left=single_endpoints(False)['m'];right=single_endpoints(True)['m']
phi={'0':add(add(X['p'],X['m'],-1),X['0'],-1),'p':X['p'],'m':X['m']}
F={'pm':{'':-1},'mp':one,'p':{'V':2},'m':{'V':2,'U':-2}}
F2={}
for a,c in F.items():
 for b,d in F.items():
  for w,k in sh(a,b).items():acc(F2.setdefault(w,{}),product_symbol(c,d),k)
T=times(change(anti(right),phi,W),left,W)
R={}
for w,c in F2.items():acc(R,product_symbol(c,T.get('0'+w,{})))

tails={w:c for w,c in R.items() if w.endswith('VV')}
assert tails=={'UUUVV':-32,'UUVVV':64}
assert R=={'UUUVV':-32,'UUVUV':-16,'UUVVU':-16,'UUVVV':64,
 'UVUUV':16,'UVUVU':16,'UVVUU':32,'UVVUV':-32,'UVVVU':-32}
def bracket(A,B):
 R=Counter()
 for a,c in A.items():
  for b,d in B.items():R[a+b]+=c*d;R[b+a]-=c*d
 return R
u={'U':1};v={'V':1};J=bracket(u,bracket(u,bracket(bracket(u,v),v)))
P=Counter()
for w,c in J.items():
 for mask in product([False,True],repeat=3):
  m=iter(mask)
  s=''.join(('D' if next(m) else 'U') if a=='U' else a for a in w)
  P[sum(mask)]+=c*R.get(s,0)
assert P=={0:48,1:0,2:0,3:0}
print('Exact pre-evaluated unit symbol support',len(R))
print('Universal VV suffix',tails)
print('Lie projection by number of D substitutions',dict(P))
