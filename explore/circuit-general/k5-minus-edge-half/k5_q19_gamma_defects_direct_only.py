
from collections import defaultdict,Counter
from itertools import permutations,combinations
from fractions import Fraction as F
from hashlib import sha256
from math import factorial,prod
from pathlib import Path
from k5_q15_geometry import INC,POS
import sys
T=[Path(p).read_text() for p in sys.argv[1:] if not p.startswith('--')]
assert [sha256(t.encode()).hexdigest() for t in T]==[
'1f789aecac3f72b2ff13b6d504cc23ca041b7eb45c37232dcf5b2cfd70dcee2f',
'bdf7c7bdc37ca5cdc5831fbaa7b868d47838664c05a34c0299948e13bbb01dc7',
'd024c438163f0e94eeb51b7bb9fd47417894a9b6e878ec3e3bed32d408158a3d']
r=defaultdict(dict)
for u,v,c in (l.split('\t') for l in T[0].splitlines()):r[u][19,v]=F(c)
M={(int(n),v):F(c) for u,n,v,c in (l.split('\t') for l in T[1].splitlines())}
P={(19,v):F(c) for u,a,i,j,v,c in (l.split('\t') for l in T[2].splitlines())
        if u=="2288828739" and a=="1288838829" and v!="2288828829"}
def add(R,T,w):
 for a,c in T.items():
    z=R.get(a,F(0))+w*c
    if z:R[a]=z
    elif a in R:del R[a]
A2=(19,'2288828739');B0=(19,'2288828829');B2=(19,'2279837829');Z=(19,'2288837739')
def dd(n,v):
 a=tuple(map(int,v));return tuple(sum(a[i] for i in S)-n for S in INC)
def sig(n,v):
 a=tuple(map(int,v));d=dd(n,v)
 for w in range(5):
  if d[w]!=0:continue
  for c in range(5):
   if c==w:continue
   signatures=[]
   for ids in permutations(i for i in range(5) if i not in (c,w)):
    dr=tuple(n-2*a[POS[tuple(sorted(e))]] for e in combinations(ids,2))
    u=tuple(2*d[i] for i in ids);v=tuple(n-2*a[POS[tuple(sorted((w,i)))]] for i in ids)
    signatures.append((n,dr,tuple(sorted((u,v)))))
   yield min(signatures)
def gamma(n,v):
 m=n//2
 return prod(F(factorial(2*(m-int(a))),4**(m-int(a))*factorial(m-int(a))) for a in v)
recipes=[]
for left,right in (('2288837649','2279846739'),('2288846559','2279855649')):
 R=r[right].copy();add(R,r[left],-F(8,7))
 f=R.pop(Z)
 add(R,M,f)
 f=R.pop(B2)
 add(R,{A2:F(8,7)},f)
 assert R[A2]==R[B0]
 f=R.pop(A2);R.pop(B0)
 add(R,P,f)
 assert all(min(dd(n,v))<=0 for n,v in R)
 G=defaultdict(set)
 for x in R:
    for t in (sig(*x) if min(dd(*x))==0 else [(x,)]):G[t].add(x)
 H=defaultdict(set)
 for U in G.values():
    for a in U:H[a].update(U)
 done=set();count=Counter();res=[]
 for x in sorted(R):
    if x in done:continue
    Q={x};S=[x]
    for y in S:
        for z in sorted(H[y]-Q):Q.add(z);S.append(z)
    done.update(Q);c=sum((R[t]*gamma(*t) for t in Q),F(0))
    count[x[0],bool(c)]+=1
    if c:res.append((min(Q),c))
 print("DIRECT ONLY GAMMA DEFECT",left,right,"physical RHS by pole",Counter(n for n,v in R),"core-signature counts",count,"remaining",len(res),flush=True)
 recipes.append((left,right,R))
 for (n,v),c in sorted(R.items()):print(f"DIRECT DEFECT RHS\t{left}\t{right}\t{n}\t{v}\t{c}")
if "--evaluate" in sys.argv:
 from functools import lru_cache
 from k5_nonpositive_deficit_examples import calculate
 @lru_cache(None)
 def value(n,v):
    a=tuple(map(int,v));ds=dd(n,v)
    k,_,c,w=min((-ds[w],-sum(ds[i]>0 for i in range(5) if i not in(c,w)),c,w)
                 for c in range(5) for w in range(5) if c!=w and ds[w]<=0)
    return calculate(a,c,w,k,n)
 for left,right,R in recipes:
    out=tuple(sum((c*value(n,v)[i] for (n,v),c in R.items()),F(0)) for i in (0,1))
    assert out==(F(0),F(0))
    print("COLD DIRECT-ONLY DEFECT",left,right,out,flush=True)

