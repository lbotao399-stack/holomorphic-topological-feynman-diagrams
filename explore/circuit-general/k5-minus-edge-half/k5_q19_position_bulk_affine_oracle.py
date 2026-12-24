"""Exact inverse-triangle K5 positive-deficit evaluator."""
import sys
from pathlib import Path
core_directory = Path(__file__).resolve().parent.parent / "cores"
if core_directory.is_dir():
    sys.path.insert(0, str(core_directory))
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from k5_q15_geometry import POS, INC, E, converges, enumeration
from k5_complete import ratio
from odd_three_point import _position_integral
from hashlib import sha256

def geometry(a,n):
 q=F(n,2)
 d=tuple(sum(a[k] for k in S)-n for S in INC)
 beta={e:q-x for e,x in zip(E,a)}
 assert 0<min(d)<=max(d)<q and converges(a,n)
 def w(i,j):return beta[tuple(sorted((i,j)))]
 for i,j in E:
    if w(i,j)+d[i]+d[j]!=q:continue
    for u in range(5):
      if u in (i,j):continue
      v,h=tuple(x for x in range(5) if x not in (i,j,u))
      stars=((w(i,v),w(i,h),q-d[j]), (w(j,v),w(j,h),q-d[i]), (d[v],d[h],q-w(i,j)))
      direct=(w(v,h),0,0)
      assert all(all(0<a<q for a in T) and q<sum(T)<n for T in stars)
      fac,r=ratio(tuple(w(k,u) for k in range(5) if k!=u),tuple(d[k] for k in range(5) if k!=u))
      assert r==4
      fac0,r0=ratio(tuple(beta.values())+(q-d[i],q-d[j],q-w(i,j)),
                   sum(stars,())+(direct[0],d[i],d[j],w(i,j)))
      assert (fac,r)==(fac0,r0)
      yield (i,j,u),stars,direct,fac

def evaluate(a,n,all_gauges=False):
 q=F(n,2);out={}
 for ctx,stars,direct,fac in geometry(a,n):
    value=tuple(fac*x for x in _position_integral(stars,direct,q))
    out[ctx]=value
    if not all_gauges:break
 assert out and len(set(out.values()))==1
 return next(iter(out.values())),tuple(out)

TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))

from functools import lru_cache
from itertools import combinations
from collections import defaultdict
from math import gcd
import sys
n=19;m=9
def deficits(a,n=19):return tuple(sum(a[j] for j in I)-n for I in INC)
def normlabel(a):return ''.join(map(str,a))
from k5_q15_geometry import orbit
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
moves=tuple((r,u) for r,e in enumerate(E) for u,f in enumerate(E) if r!=u and set(e)&set(f))
@lru_cache(None)
def known(a):
 d=deficits(a)
 if min(d)<=0:return True
 return any(a[k]==d[i]+d[j] for k,(i,j) in enumerate(E))
def score(Q):
 T=[-min(deficits(a)) for a in Q if min(deficits(a))<=0]
 return max(T,default=0),sum(x*x for x in T),len(T),len(Q)
@lru_cache(None)
def rows(t):
 roots={t}
 for r,u in moves:
  if t[r]<2 or t[u]>=m:continue
  a=move(t,r,u)
  if converges(a,n):roots.add(orbit(a))
 out={}
 for a in sorted(roots):
  D=deficits(a)
  for (v,j),(f,P,T) in ctx.items():
   if D[j]>=m or any(a[e]>=m for e in INC[j]) or any(a[r]<2 for r,z in P):continue
   if any(sum(a[e] for e in TES[e0])<m+2 for e0 in T):continue
   Q=Counter({a:-3*n+4*a[f]+2*sum(a[r] for r,z in P)})
   for r,z in P:
    for u,c in ((f,-1),(z,1)):
     b=move(a,r,u);assert converges(b,n)
     Q[orbit(b)]+=c*(n-2*a[u]-2)
   if not Q[t]:continue
   out[a,v,j]={p:c for p,c in Q.items() if c}
 return out

from functools import lru_cache
from collections import defaultdict,deque
from itertools import permutations
from time import monotonic
from zlib import decompress
from base64 import b64decode
import sys
L=133876
x=decompress(b64decode(sys.stdin.buffer.read(L)))
assert sha256(x).hexdigest()=="cf5f30941f2062f565050cbfd11aeb73f8c1ed895bd67d32e1bae604b3ceab5b"
D=defaultdict(list)
for l in x.decode().splitlines():
 a=tuple(map(int,l));d=min(deficits(a));D[d].append(a)
assert [len(D[d]) for d in (1,2,3)]==[22719,12203,1455]
budget=int(sys.argv[1]) if len(sys.argv)>1 else 400
targets={a for d in range(1,4) for a in sorted(D[d],key=lambda b:sha256(normlabel(b).encode()).digest())[:budget]}
assert all(not known(a) for a in targets)
start=monotonic()
M={}
for a in sorted(targets):M.update(rows(a))
print("SETUP",len(targets),len(M),monotonic()-start,flush=True)
q=F(19,2)
def classify(a):
 d=deficits(a)
 if min(d)<0:return -1
 if min(d)==0:return 0
 return 1 if known(a) else 2
@lru_cache(None)
def layout(stars,direct):
 P=[(0,1,2),(1,0,2)]
 return min((tuple(sorted(tuple(x[k] for k in p) for x in stars)),direct) for p in P)
def cost_context(key):
 stars,T=key
 r=[]
 for beta in stars:
  r.append(prod(int(abs(sum(beta)-x-q)+F(1,2)) for x in beta))
 return prod(r),sum(r),key
from math import prod
@lru_cache(None)
def inverse_spec(a):
 C=[]
 for _,S,T,g in geometry(a,19):
  key=layout(S,T);C.append((cost_context(key),g,key))
 if not C:raise RuntimeError(a)
 _,g,key=min(C);return g,key
@lru_cache(None)
def terminal_spec(a):
 d=deficits(a);beta={e:q-x for e,x in zip(E,a)}
 def w(i,j):return beta[tuple(sorted((i,j)))]
 L0=[]
 for z in range(5):
  if d[z]!=0:continue
  for c in range(5):
   if c==z:continue
   tr=tuple(i for i in range(5) if i not in(c,z))
   if any(d[i]<=0 for i in tr):continue
   for p in permutations(tr):
    S=(tuple(d[i] for i in p),tuple(w(i,z) for i in p));T=tuple(w(i,j) for i,j in combinations(p,2))
    K=tuple(sorted(S)),T
    g,epi=ratio(beta.values(),sum(S,())+T)
    assert epi==4
    L0.append((cost_context(K),g,K))
 assert L0
 _,g,K=min(L0);return g,K
def spec(a):
 return terminal_spec(a) if classify(a)==0 else inverse_spec(a)
def recipe(Q):
 if any(classify(a)<0 for a in Q):return None
 U=tuple((a,c) for a,c in sorted(Q.items()) if not known(a))
 if not 0<len(U)<=2:return None
 V=tuple((a,-c) for a,c in sorted(Q.items()) if known(a))
 assert all(classify(a) in (0,1) for a,c in V)
 return U,V
anchors={};edges=defaultdict(dict)
for rid,Q in sorted(M.items()):
 R=recipe(Q)
 if not R:continue
 U,V=R
 g=len(V),sum(classify(a)==0 for a,c in V),rid
 if len(U)==1:
  a,c=U[0];x=(g,c,V,rid)
  if a not in anchors or x<anchors[a]:anchors[a]=x
 else:
  (a,c),(b,d)=U
  x=(g,c,d,V,rid);y=(g,d,c,V,rid)
  if b not in edges[a] or x<edges[a][b]:edges[a][b]=x;edges[b][a]=y
print("PROJECTED","anchors",len(anchors),"edge nodes",len(edges),"pairs",sum(map(len,edges.values()))//2,flush=True)
layer=set(anchors);order=[(a,None,anchors[a]) for a in sorted(anchors)]
queue=deque(sorted(anchors))
while queue:
 a=queue.popleft()
 for b,X in sorted(edges[a].items()):
  if b not in layer:
   layer.add(b);queue.append(b);order.append((b,a,X))
print("REACHED",len(layer),"target",len(layer&targets),"target by min",Counter(min(deficits(a)) for a in layer&targets),flush=True)
if len(layer)>30000:raise MemoryError("bulk coefficients cap")
# Prune affine DAG to ancestors of selected output targets.
P={a:(b,X) for a,b,X in order}
keep=set(layer&targets)
for a,b,X in reversed(order):
 if a in keep and b is not None:keep.add(b)
inputs=set()
for a,b,X in order:
 if a in keep:inputs.update(x for x,c in X[-2])
specs={a:spec(a) for a in sorted(inputs)}
Sig=sorted({K for g,K in specs.values()},key=cost_context)
print("COEFFICIENT WORK","DAG nodes",len(keep),"inputs",len(inputs),"signature count",len(Sig),"terminal labels",sum(classify(a)==0 for a in inputs),"elapsed",monotonic()-start,flush=True)
C={}
for i,K in enumerate(Sig):
 S,T=K
 C[K]=_position_integral(S,T,q)
 if i%500==0:print("SIGNATURE",i,len(Sig),monotonic()-start,flush=True)
data={a:tuple(g*x for x in C[K]) for a,(g,K) in specs.items()}
def combine(V):return tuple(sum((c*data[a][j] for a,c in V),F(0)) for j in (0,1))
selected=[]
for a,b,X in order:
 if a not in keep:continue
 if b is None:
  _,c,V,rid=X
  data[a]=tuple(y/c for y in combine(V))
 else:
  _,c,d,V,rid=X
  data[a]=tuple((y-c*data[b][j])/d for j,y in enumerate(combine(V)))
 selected.append(rid)
for a,b,X in order:
 if a not in keep:continue
 assert all(a0 in data for a0 in M[X[-1]])
 assert all(sum((c*data[a0][j] for a0,c in M[X[-1]].items()),F(0))==0 for j in (0,1))
# Exact positivity with rational Machin bounds, not floating point.
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pis=(16*a-4*d,16*b-4*c)
assert all(min(data[a][0]+p*p*data[a][1] for p in pis)>0 for a in targets&layer)
body=''.join(f"{normlabel(a)}\t{data[a][0]}\t{data[a][1]}\n" for a in sorted(targets&layer))
recipes=''.join(repr((a,b,X[-1]))+'\n' for a,b,X in order if a in keep)
print("BULK DONE",len(targets&layer),"TABLE SHA",sha256(body.encode()).hexdigest(),"RECIPE SHA",sha256(recipes.encode()).hexdigest(),"elapsed",monotonic()-start,flush=True)
if "--emit" in sys.argv:
 from base64 import b64encode
 from zlib import compress
 print("BULK_TSV",b64encode(compress(body.encode(),9)).decode(),flush=True)
