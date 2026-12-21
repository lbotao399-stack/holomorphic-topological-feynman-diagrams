#!/usr/bin/env python3
"""K5 q=21/2 strict one-row exceptions, exact two-channel replay."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,permutations
from pathlib import Path
from sys import argv
import json
E=tuple(combinations(range(5),2));ix={e:i for i,e in enumerate(E)}
def edge(i,j):return ix[tuple(sorted((i,j)))]
def lab(a):return ''.join(format(x,'x') for x in a)
def dec(s):return tuple(int(x,16) for x in s)
P=tuple(tuple(edge(z[i],z[j]) for i,j in E) for z in permutations(range(5)))
def torbit(a):return min(tuple(a[i] for i in p) for p in P)
def cycle(A):
 c=list(range(5))
 def root(i):
  while c[i]!=i:i=c[i]
  return i
 h=0
 for j in A:
  u,v=map(root,E[j])
  if u==v:h+=1
  else:c[u]=v
 return h
cut=tuple((A,21*cycle(A)) for k in range(1,10) for A in combinations(range(10),k))
@lru_cache(None)
def strict(a):
 assert len(a)==10 and sum(a)==63 and min(a)>0
 assert all(2*sum(a[j] for j in A)>s for A,s in cut),a
def gaps(a):
 d=[sum(k for k,e in zip(a,E) if v in e)-21 for v in range(5)]
 assert min(d)>0,(a,d)
 return [k-d[v]-d[w] for k,(v,w) in zip(a,E)]
def row(o):
 a=dec(o['center']);strict(a)
 v,w=o['v'],o['w'];f=edge(v,w)
 P=[(edge(v,x),edge(w,x)) for x in range(5) if x not in (v,w)]
 C=Counter({lab(torbit(a)):-63+4*a[f]+2*sum(a[r] for r,t in P)})
 for r,t in P:
  for u,s in ((f,-1),(t,1)):
   b=list(a);b[r]-=1;b[u]+=1;b=tuple(b);strict(b)
   C[lab(torbit(b))]+=s*(19-2*a[u])
 T=o["target"];assert all(g<0 for g in gaps(dec(T))) and C.pop(T)==o["coeff"]!=0
 assert {s:k for s,k in C.items() if k}=={s:k for s,k,g in o['R']}
 for s,k,g in o['R']:assert g==0 and min(x for x in gaps(dec(s)) if x>=0)==0
 assert dec(T)==torbit(dec(T))
 return T

from itertools import combinations_with_replacement
def candidates(d):
 r=[0]*10
 row=[2*(x-2) for x in d]
 def search(k):
  if k==10:
   if any(row):return
   a=tuple(d[i]+d[j]-1-r[l] for l,(i,j) in enumerate(E))
   if min(a)>=1 and max(a)<=10 and all(2*sum(a[j] for j in A)>s for A,s in cut):
    yield torbit(a)
   return
  i,j=E[k]
  hi=min(row[i],row[j],d[i]+d[j]-2);lo=max(0,d[i]+d[j]-11)
  for z in range(lo,hi+1):
   row[i]-=z;row[j]-=z;r[k]=z
   if (j!=4 or row[i]==0) and (k!=9 or row[j]==0):
    yield from search(k+1)
   row[i]+=z;row[j]+=z
 return search(0)
root={}
for d in combinations_with_replacement(range(2,11),5):
 if sum(d)!=21:continue
 for a in candidates(d):
  assert all(g<0 for g in gaps(a))
  root[a]=d[0]
h=Counter(root.values())
assert h=={2:28,3:89,4:13}
print('q21 ALL-NEGATIVE POSITIVE exceptions',len(root),dict(sorted(h.items())))
print('ordered definitive hash',sha256(''.join(lab(a)+'\n' for a in sorted(root)).encode()).hexdigest())
