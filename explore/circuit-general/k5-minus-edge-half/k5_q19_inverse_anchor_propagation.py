from collections import Counter
from itertools import combinations
from pathlib import Path
from hashlib import sha256
from k5_q15_geometry import enumeration, INC,POS
import sys
E=tuple(combinations(range(5),2))
def deficits(a,n):return tuple(sum(a[j] for j in I)-n for I in INC)
def legal(a,n):
 d=deficits(a,n)
 if min(d)<=0:return ()
 return tuple(e for e in E if a[POS[e]]==d[e[0]]+d[e[1]])
expected={
'q19-31220-cold-input.txt':(31220,'251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45'),
'k5-q19-actual-new-total.txt':(494,'9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702'),
'k5-q19-seven-marked-new.txt':(7,'e002a6315f010efd72b78fde7d67abc94e888be2217186a7325dc9191d17be09'),
'k5-q19-wide-marked-new-20.txt':(20,'1e046089b233232f8b5bb7b6a1e7521388ed62797e9baecea44c5ffa16429ba9')
}
args=sys.argv[1:]
B=Path(args.pop(0)) if args else Path('.')
known=set()
for name,(size,digest) in expected.items():
 data=(B/name).read_bytes()
 assert sha256(data).hexdigest()==digest,(name,sha256(data).hexdigest())
 labels=data.decode().splitlines()
 assert len(labels)==size and len(set(labels))==size and all(x not in known for x in labels)
 known.update(labels)
assert len(known)==31741
print("KNOWN",len(known),flush=True)

from k5_q15_geometry import converges,orbit
from collections import defaultdict,deque
from fractions import Fraction as F
from math import gcd
from resource import getrusage,RUSAGE_SELF
from functools import lru_cache
import time
n=19;m=9
old={tuple(map(int,a)) for a in known}
old.update(tuple(map(int,x)) for x in ('2299929924','2299929933','2299939932'))
U=sorted(a for a in enumeration(n) if a not in old and min(deficits(a,n))>0 and not legal(a,n))
assert len(U)==36377
uid={a:i for i,a in enumerate(U)}
@lru_cache(maxsize=350000)
def col(b):
 d=deficits(b,n)
 if min(d)<=0 or any(b[k]==d[i]+d[j] for k,(i,j) in enumerate(E)):return -1
 return uid.get(orbit(b),-1)
def move(a,k,j):
 b=list(a);b[k]-=1;b[j]+=1;return tuple(b)
ALLMOVES=tuple((j,k) for j,e in enumerate(E) for k,f in enumerate(E) if j!=k and set(e)&set(f))
roots=set(U);start=time.monotonic()
for l,a in enumerate(U):
 for j,k in ALLMOVES:
  if a[j]<=1 or a[k]>=m:continue
  b=move(a,j,k)
  if converges(b,n):roots.add(orbit(b))
 if l%4000==0:print("ROOT SCAN",l,len(roots),round(time.monotonic()-start),flush=True)
assert len(roots)<600000
print("TARGET ROOTS",len(roots),flush=True)
TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))
def position(a,v,j,ok=False):
 D=deficits(a,n);f,P,T=ctx[v,j]
 if D[j]>=m or any(a[r]>=m for r in INC[j]) or any(a[r]<2 for r,t in P):return None
 if any(sum(a[e] for e in TES[k])<m+2 for k in T):return None
 if ok:assert converges(a,n)
 Q=Counter()
 k=col(a)
 if k>=0:Q[k]+=-3*n+4*a[f]+2*sum(a[r] for r,t in P)
 for r,t in P:
  for u,sgn in ((f,-1),(t,1)):
   b=move(a,r,u)
   if ok:assert converges(b,n)
   k=col(b)
   if k>=0:Q[k]+=sgn*(n-2*a[u]-2)
 return Q
def norm(R):
 L=sorted((j,c) for j,c in R.items() if c)
 if not L:return ()
 g=gcd(*(c for j,c in L))*(1 if L[0][1]>0 else -1)
 return tuple((j,c//g) for j,c in L)
Rows={}
for l,a in enumerate(sorted(roots)):
 for v,j in ctx:
  R=position(a,v,j,ok=True)
  if R:
   z=norm(R)
   if z:Rows.setdefault(z,(a,v,j))
 if l%20000==0:
  print("POSITION SCAN",l,len(Rows),round(time.monotonic()-start),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
  if getrusage(RUSAGE_SELF).ru_maxrss>950000:raise MemoryError('bounded position root scan')
print("POSITION DOMAIN",len(roots),"rows",len(Rows),"width",sorted(Counter(map(len,Rows)).items()),"labels",len({j for R in Rows for j,c in R}),flush=True)
def labels(J):return ''.join(''.join(map(str,U[i]))+'\n' for i in sorted(J))
def fixed(Rows,seed=()):
 known=set(seed);history=[]
 for wave in range(32):
  Z=set();G=defaultdict(list);anchors=0;cycles=0
  for R,W in Rows.items():
   v=[(j,c) for j,c in R if j not in known]
   if len(v)==1:Z.add(v[0][0])
   elif len(v)==2:
    (j,c),(k,d)=v;G[j].append((k,F(-c,d)));G[k].append((j,F(-d,c)))
  na=len(Z);seen=set()
  for i in sorted(G):
   if i in seen:continue
   q=[i];rats={i:F(1)};bad=False
   for j in q:
    for k,c in G[j]:
     z=rats[j]*c
     if k in rats:
      if z!=rats[k]:bad=True
     else:rats[k]=z;q.append(k)
   seen.update(rats)
   if bad:Z.update(rats);cycles+=1
   elif any(j in Z for j in rats):Z.update(rats);anchors+=1
  assert not known&Z
  history.append(Z);known.update(Z)
  print("PROPAGATE",wave,"new",len(Z),"singletons",na,"rank-inconsistent components",cycles,"anchored",anchors,"total",len(known),"label SHA",sha256(labels(Z).encode()).hexdigest(),flush=True)
  if not Z:break
 return known,history
known,history=fixed(Rows)
print("POSITION FIRST RESULTS",len(known),"residual",len(U)-len(known),flush=True)
if "--emit" in args:
 from base64 import b64encode
 from zlib import compress
 for name,Z in (("position-new",known),("position-residual",set(range(len(U)))-known)):
  print(name,sha256(labels(Z).encode()).hexdigest(),b64encode(compress(labels(Z).encode(),9)).decode(),flush=True)

assert len(known) == len(U) == 36377
assert sha256(labels(known).encode()).hexdigest() == "cf5f30941f2062f565050cbfd11aeb73f8c1ed895bd67d32e1bae604b3ceab5b"
print("ROOT FULL CLOSURE WITH EXPLICIT EVERY-ROW CUTS PASSED", len(known), sha256(labels(known).encode()).hexdigest(), flush=True)
