"""Exact inverse-triangle K5 positive-deficit evaluator."""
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

roots=set(targets)
for a in sorted(targets):
 for r,u in moves:
  if a[r]<2 or a[u]>=m:continue
  b=move(a,r,u)
  if converges(b,n):roots.add(orbit(b))
print("ROOTS",len(roots),monotonic()-start,flush=True)
from resource import getrusage,RUSAGE_SELF
@lru_cache(350000)
def orb(b):return orbit(b)
M={}
for ai,a in enumerate(sorted(roots)):
 D0=deficits(a)
 if min(D0)<0:continue
 for (v,j),(f,P,T) in ctx.items():
  if D0[j]>=m or any(a[e]>=m for e in INC[j]) or any(a[r]<2 for r,z in P):continue
  if any(sum(a[e] for e in TES[e0])<m+2 for e0 in T):continue
  Q=Counter({a:-3*n+4*a[f]+2*sum(a[r] for r,z in P)})
  good=True
  for r,z in P:
   for u,c in ((f,-1),(z,1)):
    b=move(a,r,u)
    if min(deficits(b))<0:good=False;break
    Q[orb(b)]+=c*(n-2*a[u]-2)
   if not good:break
  if not good:continue
  Q={p:c for p,c in Q.items() if c}
  if any(not known(p) for p in Q):M[a,v,j]=Q
 if ai%20000==0:
  memory=getrusage(RUSAGE_SELF).ru_maxrss
  print("ROW SCAN",ai,len(M),monotonic()-start,memory,flush=True)
  if memory>950000:raise MemoryError("bounded bulk scan")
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

def cheap_rank(Q):
 U=tuple((a,c) for a,c in sorted(Q.items()) if not known(a))
 V=tuple((a,-c) for a,c in sorted(Q.items()) if known(a))
 assert all(classify(a) in (0,1) for a,c in V)
 return U,V
R=[]
for rid,Q in sorted(M.items()):
 U,V=cheap_rank(Q)
 if U:R.append((rid,U,V))
layer=set();order=[];prior={}
for wave in range(30):
 added={}
 for i,(rid,U,V) in enumerate(R):
  W=[(a,c) for a,c in U if a not in layer]
  if len(W)!=1:continue
  a,c=W[0];height=1+max((prior[b] for b,d in U if b!=a),default=0)
  score=(height,len(U),len(V),sum(classify(x)==0 for x,f in V),rid)
  if a not in added or score<added[a][0]:added[a]=(score,c,i)
 print("PEEL",wave,len(added),"new selected",len(targets&added.keys()),"cumulative",len(layer)+len(added),flush=True)
 if not added:break
 layer.update(added)
 for a,(g,c,i) in sorted(added.items()):
  prior[a]=g[0];order.append((a,c,i))
print("REACHED",len(layer),"target",len(layer&targets),"target by min",Counter(min(deficits(a)) for a in layer&targets),flush=True)
keep=set(layer&targets)
for a,c,i in reversed(order):
 if a in keep:keep.update(b for b,d in R[i][1] if b!=a)
inputs=set()
for a,c,i in order:
 if a in keep:inputs.update(x for x,f in R[i][2])
if len(inputs)>45000:raise MemoryError("numeric bulk bounded input cap")
G={}
def gg(x):
 if x not in G:G[x]=ratio((x,),())[0]
 return G[x]
from odd_three_point import _with_measure, _multiply, _unit_star
from itertools import product
from math import factorial
@lru_cache(None)
def bs(s):
 Nu=tuple(sum(s)-x-q for x in s)
 O=tuple(int(abs(x)-F(1,2)) for x in Nu)
 shifts=tuple(int(-x-F(1,2)) for x in Nu)
 return O,shifts,F(1)/gg(2*q-sum(s))
def shape_sig(S,T):
 Kin=[];U=-int(2*T[1]);V=-int(2*T[2]);f=prod(gg(x) for x in T if x)
 for s in S:
  O,shift,g=bs(s);Kin.append(O);U+=shift[1];V+=shift[0];f*=g
 return (tuple(sorted(Kin)),U,V),f
@lru_cache(None)
def kern(O):
 X=Counter()
 for I in product(*(range(x+1) for x in O)):
  z=int(q-F(3,2))-sum(I)
  assert z>0
  p=F(2)**(int(F(5,2)-q)-sum(I))*factorial(z-1)*prod(factorial(m+k)//(factorial(k)*factorial(m-k)) for m,k in zip(O,I))
  X[-I[1],-I[0],-z]+=p
 return X
@lru_cache(96)
def shape_product(K):
 X={(0,0,0):F(1)}
 for O in K:X=_multiply(X,kern(O))
 return X
@lru_cache(None)
def quad(sig):
 K,U,V=sig;Y=[F(0),F(0)]
 for (a,b,t),c in shape_product(K).items():
  for j,z in enumerate(_with_measure(a+U,b+V,t,q)):Y[j]+=c*z
 return tuple(Y)
specs={a:spec(a) for a in sorted(inputs)}
Sig={};AT={}
for a,(g,(S,T)) in specs.items():
 K,f=shape_sig(S,T);AT[a]=g*f,K;Sig.setdefault(K,(S,T,f))
del specs, roots, prior, added
for fn in (orb, orbit, layout, inverse_spec, terminal_spec, rows):
 fn.cache_clear()
import gc
gc.collect()
print("COEFFICIENT WORK","DAG nodes",len(keep),"inputs",len(inputs),"signature count",len(Sig),"kernel product count",len({K[0] for K in Sig}),"terminal labels",sum(classify(a)==0 for a in inputs),"elapsed",monotonic()-start,flush=True)
for i,K in enumerate(sorted(Sig,key=lambda K:(prod(prod(x+1 for x in O) for O in K[0]),K))):
 Y=quad(K)
 if i<20 or i%251==0:
  S,T,f=Sig[K]
  assert tuple(f*y for y in Y)==_position_integral(S,T,q)
 if i%500==0:print("SIGNATURE",i,len(Sig),monotonic()-start,getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
print("CACHE",quad.cache_info(),shape_product.cache_info(),kern.cache_info(),_with_measure.cache_info(),flush=True)
data={a:tuple(g*x for x in quad(K)) for a,(g,K) in AT.items()}
def combine(V):return tuple(sum((c*data[a][j] for a,c in V),F(0)) for j in (0,1))
selected=[]
for a,c,i in order:
 if a not in keep:continue
 rid,U,V=R[i]
 data[a]=tuple(y/c for y in combine(tuple(V)+tuple((b,-d) for b,d in U if b!=a)))
 selected.append(rid)
for a,c,i in order:
 if a not in keep:continue
 assert all(a0 in data for a0 in M[R[i][0]])
 assert all(sum((c*data[a0][j] for a0,c in M[R[i][0]].items()),F(0))==0 for j in (0,1))
# Exact positivity with rational Machin bounds, not floating point.
def arctan(r):
 h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(20)),F(0));return h,h+F(1,41*r**41)
a,b=arctan(5);c,d=arctan(239);pis=(16*a-4*d,16*b-4*c)
assert all(min(data[a][0]+p*p*data[a][1] for p in pis)>0 for a in targets&layer)
body=''.join(f"{normlabel(a)}\t{data[a][0]}\t{data[a][1]}\n" for a in sorted(targets&layer))
recipes=''.join(repr((a,c,R[i][0]))+'\n' for a,c,i in order if a in keep)
print("BULK DONE",len(targets&layer),"TABLE SHA",sha256(body.encode()).hexdigest(),"RECIPE SHA",sha256(recipes.encode()).hexdigest(),"elapsed",monotonic()-start,flush=True)
if "--emit" in sys.argv:
 from base64 import b64encode
 from zlib import compress
 print("BULK_TSV",b64encode(compress(body.encode(),9)).decode(),flush=True)

