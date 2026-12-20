
from itertools import combinations_with_replacement,combinations
from collections import Counter
from hashlib import sha256
from k5_q15_geometry import E,INC,POS,orbit,converges
n=19;m=9
def comp(k,d):
 if d==1:
  yield (k,);return
 for i in range(k+1):
  for r in comp(k-i,d-1):yield (i,)+r
def profile(a):
 return tuple(sum(a[k] for k in I)-n for I in INC)
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
def reducing(a,k):
 d=profile(a);assert d.count(-k)==1;j=d.index(-k)
 ref=tuple(a[i] for i in INC[j]);assert max(ref)<m
 W=tuple(v for v in range(5) if v!=j)
 weak=[T for T in combinations(W,3) if sum(a[POS[e]] for e in combinations(T,2))==m+1]
 assert len(weak)<=1
 for v in W:
  if weak and v in weak[0]:continue
  f=POS[tuple(sorted((v,j)))]
  r=[(POS[tuple(sorted((v,i)))],POS[tuple(sorted((j,i)))]) for i in W if i!=v]
  if any(a[i]<2 for i,l in r):continue
  c=-3*n+4*a[f]+2*sum(a[i] for i,l in r)
  assert c%2
  S=[move(a,i,g) for i,l in r for g in (f,l)]
  assert all(converges(b,n) and min(profile(b))==-k+1 for b in S)
  return v,j,c,tuple(S)
 raise AssertionError(('no reducing row',a,k))
allraw=set()
for k in range(m-1,n-3):
 s=n-k;U=set()
 for star in combinations_with_replacement(range(1,m+1),4):
  if sum(star)!=s:continue
  for e in comp(s-3,6):
   a=star+tuple(m-x for x in e)
   if converges(a,n) and min(profile(a))==-k:U.add(orbit(a))
 if not U:continue
 rows=[];P=Counter()
 for a in sorted(U):
  v,j,c,T=reducing(a,k);allraw.add(a);allraw.update(T)
  rows.append(repr((a,v,j,c))+'\n')
  P[max(a[i] for i in INC[j])]+=1
 print("MONOTONE",k,len(U),dict(sorted(P.items())),sha256(''.join(rows).encode()).hexdigest(),flush=True)
print("ALL RAW",len(allraw),flush=True)
import numpy as np
C=np.zeros((10,1022),dtype=np.int16);L=np.zeros(1022,dtype=np.int16)
for k in range(1,1023):
 G=list(range(5));h=size=0
 def f(i):
  while G[i]!=i:i=G[i]
  return i
 for e,(i,j) in enumerate(E):
  if k>>e&1:
   size+=1;C[e,k-1]=2;i,j=f(i),f(j)
   if i!=j:G[i]=j;h+=1
 L[k-1]=size-h
R=sorted(allraw)
margin=min(int((np.array(R[x:x+256],dtype=np.int16)@C-n*L).min()) for x in range(0,len(R),256))
assert margin>0
print("CUTS",len(R),margin,flush=True)
