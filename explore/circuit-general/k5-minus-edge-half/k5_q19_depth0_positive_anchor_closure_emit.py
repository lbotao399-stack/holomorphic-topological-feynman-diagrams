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

from functools import lru_cache
from fractions import Fraction as F
from collections import defaultdict
from resource import getrusage,RUSAGE_SELF
from math import gcd
from time import monotonic
from itertools import combinations
import sys
KLIST=tuple(map(int,(a for a in sys.argv[1:] if a!="--emit"))) or (0,)
from k5_q15_geometry import INC,POS
E=tuple(combinations(range(5),2))
TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))

moves=tuple((r,u) for r,e in enumerate(E) for u,f in enumerate(E) if r!=u and set(e)&set(f))
def domain(k):
 if k==0:
  from k5_q15_geometry import enumeration
  return {a for a in enumeration(n) if min(profile(a))==0}
 s=n-k;U=set()
 for star in combinations_with_replacement(range(1,m+1),4):
  if sum(star)!=s:continue
  caps=tuple(min(m-1,star[i]+star[j]-1) for i,j in combinations(range(4),2))
  suffix=tuple(sum(caps[i:]) for i in range(7))
  def bounded(k,z,T):
   if k==6:
    if z==0:yield T
    return
   for x in range(max(0,z-suffix[k+1]),min(z,caps[k])+1):
    yield from bounded(k+1,z-x,T+(x,))
  for e in bounded(0,s-3,()):
   a=star+tuple(m-x for x in e)
   if converges(a,n) and min(profile(a))==-k:U.add(orbit(a))
 return U
def normalize(Q):
 S=sorted((a,c) for a,c in Q.items() if c)
 if not S:return ()
 g=gcd(*(x for a,x in S))*(1 if S[0][1]>0 else -1)
 return tuple((a,x//g) for a,x in S)
def batch(k):
 start=monotonic()
 U=domain(k);labels=sorted(U);ids={a:i for i,a in enumerate(labels)}
 def lab(a):return ''.join(map(str,a))
 P=Counter();M0=set()
 for a in labels:
  dd=profile(a);J=[j for j in range(5) if dd[j]==-k]
  if len(J)>1:P["tied minimum"]+=1;continue
  j=J[0]
  if any(dd[v]==-k+1 for v in range(5) if v!=j):P["second minimum adjacent"]+=1;continue
  if any(a[t]==m for t in INC[j]):P["cap reference"]+=1;continue
  W=[v for v in range(5) if v!=j]
  for v in W:
   f,S,T=ctx[v,j]
   if any(a[r]<2 for r,u in S):continue
   if any(sum(a[e] for e in TES[t])<m+2 for t in T):continue
   P["direct monotone"]+=1;M0.add(a);break
  else:P["weak triangles or donor slack"]+=1
 print("DEPTH",k,len(U),dict(P),flush=True)
 assert sum(P.values())==len(U)
 U-=M0;labels=sorted(U);ids={a:i for i,a in enumerate(labels)}
 roots=set(U)
 for a in labels:
  for r,t in moves:
   if a[r]<2 or a[t]>=m:continue
   b=move(a,r,t)
   if min(profile(b)) < -k:continue
   if converges(b,n):roots.add(orbit(b))
 print("ROOTS",k,len(roots),round(monotonic()-start,2),flush=True)
 @lru_cache(350000)
 def col(b):
  d=min(profile(b))
  if d < -k:return -2
  if d > -k:return -1
  return ids.get(orbit(b),-1)
 rows={};totseen=0
 for j,a in enumerate(sorted(roots)):
  d=profile(a);col0=col(a)
  for (v,w),(f,S,T) in ctx.items():
   if any(a[r]>=m for r in INC[w]) or d[w]>=m or any(a[r]<2 for r,t in S):continue
   if any(sum(a[e] for e in TES[t])<m+2 for t in T):continue
   R=Counter()
   if col0>=0:R[col0]+=-3*n+4*a[f]+2*sum(a[r] for r,t in S)
   ok=True
   for r,t in S:
    for q,s in ((f,-1),(t,1)):
     b=move(a,r,q);col1=col(b)
     if col1==-2:ok=False;break
     if col1>=0:R[col1]+=s*(n-2*a[q]-2)
    if not ok:break
   if not ok:continue
   X=normalize(R)
   if X:rows.setdefault(X,(a,v,w))
  if j%20000==0:print("SCAN",k,j,len(rows),round(monotonic()-start,2),flush=True)
  if getrusage(RUSAGE_SELF).ru_maxrss>900000:raise MemoryError("negative shallow depth memory guard")
 print("ROWS",k,len(rows),sorted(Counter(map(len,rows)).items()),flush=True)
 resolved=set()
 for wave in range(10):
  Z=set();G=defaultdict(list);cycles=0
  for sr in rows:
   R=[(a,c) for a,c in sr if a not in resolved]
   if len(R)==1:Z.add(R[0][0])
   elif len(R)==2:
    (a,c),(b,d)=R;G[a].append((b,F(-c,d)));G[b].append((a,F(-d,c)))
  seen=set()
  for i in sorted(G):
   if i in seen:continue
   rat={i:F(1)};L=[i];bad=False
   for j in L:
    for k0,r in G[j]:
     u=r*rat[j]
     if k0 in rat:bad |= rat[k0]!=u
     else:rat[k0]=u;L.append(k0)
   seen.update(rat)
   if bad:cycles+=1
   if bad or Z&rat.keys():Z.update(rat)
  resolved.update(Z)
  print("PEEL",k,wave,len(Z),len(resolved),"nonunit cycles",cycles,flush=True)
  if not Z:break
 last=sorted(set(range(len(U)))-resolved)
 rec=''.join(lab(labels[j])+'\n' for j in sorted(resolved))
 fail=''.join(lab(labels[j])+'\n' for j in last)
 print("CLOSURE",k,len(resolved)+len(M0),len(last),sha256(rec.encode()).hexdigest(),sha256(fail.encode()).hexdigest(),flush=True)
 if k==0:
  assert len(last)==12231 and len(resolved)+len(M0)==104448
  assert sha256(fail.encode()).hexdigest()=="a3c65f3c6d72ae21977414efcc5a0a59242394c9a781ee7dbbd95472c4909120"
 if len(last)<=500:print("LAST",k,[lab(labels[j]) for j in last],flush=True)
 if "--emit" in sys.argv:
  from base64 import b64encode
  from zlib import compress
  d=b64encode(compress(fail.encode(),9)).decode()
  for i in range(0,len(d),16000):print("RESIDUAL",i//16000,d[i:i+16000],flush=True)
for k in KLIST:batch(k)

