
from collections import Counter,defaultdict
from itertools import combinations,permutations
from hashlib import sha256
from k5_q15_geometry import E,INC,POS,orbit,converges
from fractions import Fraction as F
n=19
def comp(n,k):
 if k==1:
  yield (n,);return
 for i in range(n+1):
  for U in comp(n-i,k-1):yield (i,)+U
def bit(e):
 return tuple(int(x in e) for x in E)
tri={(0,1),(0,2),(1,2)}
cyc={(0,1),(1,2),(2,3),(3,4),(0,4)}
patterns=(('triangle',tri,3),('pentagon',cyc,2),('complement_triangle',set(E)-tri,1))
U=set()
for name,P,h in patterns:
 S=bit(P)
 perms=[]
 for p in permutations(range(5)):
  idx=tuple(POS[tuple(sorted((p[i],p[j])))] for i,j in E)
  if tuple(S[k] for k in idx)==S:perms.append(idx)
 table=Counter()
 acc=0
 for p in perms:
  used=set();lens=[]
  for i in range(10):
   if i in used:continue
   k=i;t=0
   while k not in used:used.add(k);t+=1;k=p[k]
   lens.append(t)
  lens=tuple(sorted(lens));table[lens]+=1
  A=[1]+[0]*h
  for l in lens:
   for z in range(l,h+1):A[z]+=A[z-l]
  acc+=A[h]
 A=set();hr=set()
 for H in comp(h,10):
  G=min(tuple(H[i] for i in p) for p in perms)
  if G in hr:continue
  hr.add(G)
  R=tuple(x+2*y for x,y in zip(S,H))
  deg=tuple(sum(R[i] for i in J) for J in INC)
  assert all(d%2==0 for d in deg) and sum(R)==9 and max(R)<=7
  alpha=tuple(3+(deg[v]+deg[w]-2*R[i])//2 for i,(v,w) in enumerate(E))
  assert converges(alpha,n)
  a=orbit(alpha);A.add(a)
 assert len(A)==len(hr)==acc//len(perms)
 assert U.isdisjoint(A);U.update(A)
 print("PARITY",name,"group",len(perms),"orbits",len(A),"min2/3",sorted(Counter(min(sum(a[j] for j in I)-n for I in INC) for a in A).items()),"cycle types",sorted(table.items()),flush=True)
for k in (2,3):
 S=sorted(a for a in U if min(sum(a[i] for i in I)-n for I in INC)==k)
 D=sha256(''.join(''.join(map(str,a))+'\n' for a in S).encode()).hexdigest()
 assert D=={2:'5304303ba61b7b7de7b77533d1ad900ae2c2b83ca5c5ed42cabb944ca1684c12',3:'2c884886a22f61285c37cee8936f6850e51a800cc0e82cf760e2c3fe3b486a3a'}[k]
 print(k,len(S),D,flush=True)
