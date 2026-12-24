
from collections import Counter
from itertools import combinations,permutations
from hashlib import sha256
from fractions import Fraction as F
from k5_q15_geometry import E,INC,POS,orbit,converges
def comp(n,k):
 if k==1:
  yield (n,);return
 for i in range(n+1):
  for U in comp(n-i,k-1):yield (i,)+U
def bit(e):
 return tuple(int(x in e) for x in E)
tri={(0,1),(0,2),(1,2)}
cyc={(0,1),(1,2),(2,3),(3,4),(0,4)}
patterns=(('triangle',tri),('pentagon',cyc),('complement_triangle',set(E)-tri))
def orbit_count(P,k):
 if k<0:return 0
 out=0
 for p in P:
  used=set();lengths=[]
  for z in range(10):
   if z in used:continue
   t=0;x=z
   while x not in used:used.add(x);t+=1;x=p[x]
   lengths.append(t)
  A=[1]+[0]*k
  for l in lengths:
   for z in range(l,k+1):A[z]+=A[z-l]
  out+=A[k]
 assert out%len(P)==0
 return out//len(P)
GS=[]
for name,E0 in patterns:
 S=bit(E0);G=[]
 for p in permutations(range(5)):
  idx=tuple(POS[tuple(sorted((p[i],p[j])))] for i,j in E)
  if tuple(S[k] for k in idx)==S:G.append(idx)
 GS.append((name,S,G))
for n in (11,13,15,17,19,21,23):
 m=n//2;A=set();hist=[]
 for name,S,G in GS:
  h=(n-10-sum(S))//2
  if h<0:hist.append((name,0,0));continue
  raw=orbit_count(G,h)
  Es=set(range(10));reject=0
  while Es:
   e=min(Es);orb={g[e] for g in G};Es-=orb
   stabilizer=[g for g in G if g[e]==e]
   need=(m-S[e]+1)//2
   reject+=orbit_count(stabilizer,h-need)
  seen=set();Q=set()
  for H in comp(h,10):
   h0=min(tuple(H[i] for i in p) for p in G)
   if h0 in seen:continue
   seen.add(h0);r=tuple(x+2*y for x,y in zip(S,H))
   d=tuple(sum(r[j] for j in I) for I in INC);assert all(v%2==0 for v in d)
   a=tuple(3+(d[v]+d[w]-2*r[k])//2 for k,(v,w) in enumerate(E))
   allowed=max(r)<=m-1
   assert allowed==converges(a,n)
   if allowed:Q.add(orbit(a))
  assert len(seen)==raw and len(Q)==raw-reject and Q.isdisjoint(A)
  hist.append((name,raw,reject));A.update(Q)
 M=Counter(min(sum(a[j] for j in I)-n for I in INC) for a in A)
 W=''.join(''.join(map(str,a))+'\n' for a in sorted(A))
 example=min(A,default=())
 print(n,len(A),sorted(M.items()),hist,sha256(W.encode()).hexdigest(),example,flush=True)
