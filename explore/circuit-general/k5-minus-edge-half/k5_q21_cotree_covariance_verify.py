#!/usr/bin/env python3
"""Independent exact q=21/2 Q19-to-Q21 cotree-fiber certificate."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations,permutations
from operator import itemgetter
from pathlib import Path
from sys import argv,stdin
E=tuple(combinations(range(5),2))
P={e:i for i,e in enumerate(E)}
A=tuple(map(int,"3488488563"))
W=(F(-3079200653,84641725808640),F(2686996433,728976209215488))
V=2
S=sum(A[i] for i,e in enumerate(E) if V in e)
PER=tuple(itemgetter(*(P[tuple(sorted((r[i],r[j])))] for i,j in E)) for r in permutations(range(5)))
def orb(a):return min(f(a) for f in PER)
def rank(B):
 p=list(range(5))
 def root(i):
  while p[i]!=i:i=p[i]
  return i
 s=0
 for i in B:
  x,y=map(root,E[i])
  if x!=y:p[x]=y;s+=1
 return s
cuts=tuple((I,len(I)-rank(I)) for mask in range(1,1023)
           for I in [tuple(i for i in range(10) if (mask>>i)&1)])
trees=tuple(B for B in combinations(range(10),4) if rank(B)==4)
assert len(trees)==125 and S==19
raw=stdin.buffer.read() if len(argv)==1 or argv[1]=="-" else Path(argv[1]).read_bytes()
assert sha256(raw).hexdigest()=="99fcfa9f4b4679ed8152fb5b8a909a58fce6ecece84e5822ac129be87f605973"
data={}
margin=1000
for line in raw.decode("ascii").splitlines():
 p,A0,B0=line.split("\t");a=tuple(int(c,36) for c in p)
 assert a not in data and a==orb(a) and len(a)==10 and sum(a)==63
 data[a]=F(A0),F(B0)
 margin=min(margin,min(2*sum(a[i] for i in I)-21*h for I,h in cuts))
assert len(data)==63 and margin>=1
group=[[] for _ in range(4)]
by_mark=[[] for _ in range(10)]
all_targets=set()
for B in trees:
 C=tuple(i for i in range(10) if i not in B)
 X=orb(tuple(a+int(i in C) for i,a in enumerate(A)))
 all_targets.add(X)
 group[sum(V in E[i] for i in C)].append(X)
 for i in C:by_mark[i].append(X)
assert all_targets==data.keys()
assert tuple(map(len,group))==(1,12,48,64)
def pair(B):return tuple(sum(data[a][i] for a in B) for i in range(2))
assert pair([a for B in group for a in B])==W
for i,B in enumerate(by_mark):assert pair(B)==tuple(F(2*A[i],19)*x for x in W)
F0,F1,F2,F3=map(pair,group)
assert F0==tuple(-a+b+2*c for a,b,c in zip(W,F2,F3))

from itertools import product
def add(A,B,lam=F(1)):return tuple(x+lam*y for x,y in zip(A,B))
def mul(A,c):return tuple(c*x for x in A)
# Normalize by I_q only after computing the exact covariance numerator.
# A pi^5 + B pi^7 has sign of A+B*pi^2.
pilo=F(314159265358979323846,10**20);pihi=F(314159265358979323847,10**20)
def negative(v):return max(v[0]+v[1]*pilo*pilo,v[0]+v[1]*pihi*pihi)<0
Q=F(19,2)
for i,j in combinations(range(10),2):
 J=[]
 for B in trees:
  if i not in B and j not in B:
   X=orb(tuple(a+int(k not in B) for k,a in enumerate(A)))
   J.append(X)
 diff=add(pair(J),W,-A[i]*A[j]/(Q*Q))
 assert negative(diff),(i,j,diff)
print("ALL_45_STRICT_COTREE_CORRELATIONS",45,"second_q_layer_covariance_numerator=diff/(q+1)")
