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

from sys import stdout
def emit(center,v,w):
 a=dec(center);strict(a)
 f=edge(v,w)
 pairs=[(edge(v,i),edge(w,i)) for i in range(5) if i not in (v,w)]
 C=Counter({lab(torbit(a)):-63+4*a[f]+2*sum(a[r] for r,t in pairs)})
 for r,t in pairs:
  for u,s in ((f,-1),(t,1)):
   b=list(a);b[r]-=1;b[u]+=1;b=tuple(b);strict(b)
   C[lab(torbit(b))]+=s*(19-2*a[u])
 return {a:c for a,c in C.items() if c}
def validate(o):
 Z=emit(o['center'],o['v'],o['w'])
 T=o['target'];assert dec(T)==torbit(dec(T)) and all(g<0 for g in gaps(dec(T)))
 assert Z.pop(T)==o['coeff']!=0 and Z=={a:k for a,k,_ in o['R']}
 for a,k,f in o['R']:
  g=min((z for z in gaps(dec(a)) if z>=0),default=None)
  assert (f=='exception' and g is None) or (f==0 and g==0)
 return o
if len(argv)<=3:
 M=Path(argv[1]);A=Path(argv[2])
 d=json.loads(M.read_bytes())
 d['anchors']=[line.split() for line in A.read_text().splitlines()]
else:d=json.loads(argv[4])
D={a:(F(b),F(c)) for a,b,c in d['anchors']}
assert len(D)==len(d['anchors'])==414
seedset=set(D)
tall=d['all_exception_labels']
assert sha256(('\n'.join(tall)+'\n').encode()).hexdigest()=='a0612b58de847f979df6a41818461e2238ec920b505f7e26bc48ef843c0fb2c5'
assert len(tall)==len(set(tall))==130 and seedset.isdisjoint(tall)
lo=F(314159265358979323846,10**20); hi=F(314159265358979323847,10**20)
def positive(z):return min(z[0]+z[1]*p*p for p in (lo,hi))>0
assert all(positive(z) for z in D.values())
def solve(o):
 validate(o)
 return tuple(-sum(c*D[a][i] for a,c,_ in o['R'])/o['coeff'] for i in range(2))
for j,W in enumerate([d['conditional_recipes'],*d['waves']]):
 add={o['target']:solve(o) for o in W}
 assert len(add)==len(W) and D.keys().isdisjoint(add)
 assert all(positive(z) for z in add.values())
 D.update(add)
 print('VERIFIED EXACT WAVE',j,len(add),file=__import__('sys').stderr)
assert set(tall)==D.keys()-seedset
for a,p,q in d['old_three_values']:assert D[a]==(F(p),F(q))
for o in d['old_three']:assert solve(o)==D[o['target']]
for o in d['other_checked_rows']:
 row=emit(o['center'],o['v'],o['w']);assert row==dict(o['Z'])
 assert tuple(sum(k*D[a][i] for a,k in row.items()) for i in range(2))==(0,0)
assert len(d['other_checked_rows'])==77
print('verified exact widths / two-channel position controls',len(tall),len(d['other_checked_rows']),file=__import__('sys').stderr)
for a in tall:print(a,*D[a],sep='\t')
