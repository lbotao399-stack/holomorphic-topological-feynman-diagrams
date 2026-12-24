"""Exact all-graph Laman four-loop reduction classes at H=T=1."""
from itertools import combinations,permutations
from collections import Counter
N=6
edges=tuple(combinations(range(N),2))
eindex={e:k for k,e in enumerate(edges)}
strata=[(sum(1<<k for k,(a,b) in enumerate(edges) if (v>>a&1) and (v>>b&1)),2*v.bit_count()-3) for v in range(1<<N) if v.bit_count()>=2]
def lam(mask):
 return all((mask&em).bit_count()<=n for em,n in strata)
def reduce(mask):
 es=[(a,b,0) for i,(a,b) in enumerate(edges) if (mask>>i)&1]
 P=0;sp=0
 while len(es)>1:
  pair=next(((i,j) for i,j in combinations(range(len(es)),2) if es[i][:2]==es[j][:2]),None)
  if pair is not None:
   i,j=pair; x,y,n=es[i];_,_,m=es[j]
   P+=int(n%2==m%2==0)
   es=[e for k,e in enumerate(es) if k not in (i,j)]+[(x,y,n+m+1)]
   sp+=1
   continue
  deg=Counter(v for e in es for v in e[:2])
  v=next((v for v,d in sorted(deg.items()) if d==2),None)
  if v is None:break
  i,j=[k for k,e in enumerate(es) if v in e[:2]]
  x,y=sorted((set(es[i][:2])|set(es[j][:2]))-{v})
  n,m=es[i][2],es[j][2]
  P+=int(n%2==m%2==1)
  es=[e for k,e in enumerate(es) if k not in (i,j)]+[(x,y,n+m)]
 if len(es)==1:
  assert es[0][2]==4 and P in (2,4)
  return ("SP",P)
 V={v for a,b,n in es for v in (a,b)};m=len(es);s=len(V)
 assert sum(n for a,b,n in es)+m-s+1==4
 odd=sum(n%2 for a,b,n in es)
 if (s,m)==(6,9):
  assert odd==P==sp==0
  pairset={(a,b) for a,b,n in es}
  triangle=any(all((a,b) in pairset for a,b in combinations(T,2)) for T in combinations(V,3))
  return ("prism" if triangle else "K33",P)
 if (s,m)==(5,8):
  assert odd==P==sp==0
  return ("W4",P)
 if (s,m)==(4,6):
  assert odd==P==sp==1
  return ("K4",P)
 raise AssertionError((es,P,sp))
labels={sum(1<<i for i in E) for E in combinations(range(len(edges)),9) if lam(sum(1<<i for i in E))}
cc=Counter(map(reduce,labels));seen=set();iso=Counter()
for v in sorted(labels):
 if v in seen:continue
 T=[e for i,e in enumerate(edges) if v>>i&1];orig=reduce(v)
 orbit={sum(1<<eindex[tuple(sorted((p[a],p[b])))] for a,b in T) for p in permutations(range(N))}
 assert all(reduce(w)==orig and w in labels for w in orbit)
 seen|=orbit;iso[orig]+=1
assert seen==labels
print("all labeled Laman graphs",len(labels),"isomorphism classes",sum(iso.values()))
print("labeled by residual class and prefix pi power",sorted(cc.items()))
print("unlabeled by residual class and prefix pi power",sorted(iso.items()))

ear=((0,1),(0,2),(1,2),(0,3),(2,3),(1,4),(2,4),(0,5),(1,5))
ear_mask=sum(1<<eindex[e] for e in ear)
assert ear_mask in labels and reduce(ear_mask)==('SP',4) and iso['SP',4]==1
print("unique SP pi^4 class is the fully eared triangle")
