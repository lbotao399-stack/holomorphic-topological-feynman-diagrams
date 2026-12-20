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


def rel(a,n,v,j):
    f=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
    D=-3*n+4*a[f]+2*sum(a[r] for r,t in K);assert D%2
    R=Counter()
    for r,t in K:
        for w,sgn in ((f,-1),(t,1)):
            b=list(a);b[r]-=1;b[w]+=1;b=tuple(b)
            if not converges(b,n):return None
            R[orbit(b)]+=sgn*(n-2*a[w]-2)
    return D,tuple(sorted((b,c) for b,c in R.items() if c))


from k5_q15_geometry import orbit
from k5_q7 import COTREES
from collections import defaultdict
from hashlib import sha256
def unpack(a):return tuple(map(int,a))
def label(a):return ''.join(map(str,a))
def deficits(a,n):return tuple(sum(a[k] for k in I)-n for I in INC)
def kind(a,n):
 d=deficits(a,n)
 if min(d)<=0:return "terminal"
 if any(a[k]==d[i]+d[j] for k,(i,j) in enumerate(E)):return "inverse"
 return "old"
S=unpack('2288828823');P=unpack('2388939924')
R={
 '2299929924':((S,9,F(1)),(P,(1,0),F(1,13))),
 '2299929933':((S,5,F(1)),(P,(4,0),F(1)),(S,6,F(-1)),(S,4,F(1))),
 '2299939932':((S,5,F(-1)),(S,4,F(-1,2)),(S,9,F(-1,2)),(P,(4,0),F(1)),(S,6,F(1)))
}
RAW=defaultdict(set)
def cut(a,n):
 from itertools import combinations
 h={}
 for k in range(1,10):
  for J in combinations(range(10),k):
   G=list(range(5));rank=0
   def f(u):
    while G[u]!=u:u=G[u]
    return u
   for j in J:
    u,v=(f(x) for x in E[j])
    if u!=v:G[u]=v;rank+=1
   h[J]=2*sum(a[j] for j in J)-n*(k-rank)
 return min(h.values())
def RHS():
 for t,Q in sorted(R.items()):
  W=Counter();L=Counter()
  for a,j,c in Q:
   if isinstance(j,int):
    RAW[17].add(a)
    L[a]+=c*F(2*a[j],17)
    for C in COTREES:
     b=tuple(x+(i in C) for i,x in enumerate(a));RAW[19].add(b)
     if j in C:W[orbit(b)]+=c
   else:
    v,w=j;V=rel(a,19,v,w);assert V is not None
    D,Z=V;W[a]+=c*D;RAW[19].add(a)
    for b,x in Z:W[b]+=c*x
    e=POS[tuple(sorted((v,w)))]
    for k in range(5):
     if k in j:continue
     r=POS[tuple(sorted((v,k)))];f=POS[tuple(sorted((w,k)))]
     for q in (e,f):
      u=list(a);u[r]-=1;u[q]+=1;RAW[19].add(tuple(u))
  a=unpack(t);assert W.pop(a)==1
  X={b:-c for b,c in W.items() if c};Y={b:c for b,c in L.items() if c}
  assert all(kind(b,19)=="inverse" for b in X)
  print("RECIPE",t,"rows",len(Q),"upper",Counter(kind(b,19) for b in X),"lower",Counter(kind(b,17) for b in Y),flush=True)
  yield t,X,Y
T=list(RHS());mins={n:(len(V),min(cut(a,n) for a in V)) for n,V in RAW.items()}
assert all(w>0 for k,w in mins.values())
print("CUTS",mins,flush=True)
body=''.join(f"{t}\t{n}\t{label(a)}\t{c}\n" for t,X,Y in T for n,D in ((17,Y),(19,X)) for a,c in sorted(D.items()))
assert sha256(body.encode()).hexdigest()=="f0d8397be806ee667449a0b6a4085d49748810faefe23a8831c6a53b5bd7b744"
print("RHS_SHA",sha256(body.encode()).hexdigest(),flush=True)

from functools import lru_cache
@lru_cache(None)
def val(a,n):return evaluate(a,n)[0]
for t,X,Y in T:
 J=tuple(sum((c*val(a,19)[i] for a,c in X.items()),F(0)) for i in (0,1))
 print("UPPER CONTRIBUTION",t,J,"LOWER",[(label(a),str(c)) for a,c in Y.items()],flush=True)

def expand_chain(n,t,recipe):
 W=Counter(); L=Counter()
 for sl,j,c in recipe:
  a=unpack(sl)
  assert converges(a,n-2)
  RAW[n-2].add(a)
  L[a]+=c*F(2*a[j],n-2)
  for C in COTREES:
   b=tuple(x+(i in C) for i,x in enumerate(a));assert converges(b,n);RAW[n].add(b)
   if j in C:W[orbit(b)]+=c
 assert W.pop(unpack(t))==1
 return {b:-c for b,c in W.items() if c},{b:c for b,c in L.items() if c}
S13="1266626622";S15="2277727722";S17="2288828823"
X15,Y13=expand_chain(15,S15,((S13,3,F(1)),(S13,0,F(1,2)),(S13,2,F(-1,2))))
X17,Y15=expand_chain(17,S17,((S15,0,F(1)),))
assert sum(kind(a,15)=="terminal" for a in X15)==1
print("SINGLE TERMINAL",[(label(a),str(c)) for a,c in X15.items() if kind(a,15)=="terminal"])
for n,X in ((13,Y13),(15,X15),(17,X17)):
 assert all(kind(a,n)!="old" for a in X)
 print("CHAIN TYPE",n,Counter(kind(a,n) for a in X),flush=True)
from importlib import import_module
@lru_cache(None)
def direct(a,n):
 if kind(a,n)=="inverse":return val(a,n)
 assert kind(a,n)=="terminal"
 return termctx[n]["terms"](a)
import k5_q15_gamma_cached_direct as q15_terminal
termctx={15:vars(q15_terminal)}
def combine(n,X):
 return tuple(sum((c*direct(a,n)[i] for a,c in X.items()),F(0)) for i in (0,1))
def plus(U,V,c=F(1)):
 return tuple(u+c*v for u,v in zip(U,V))
assert set(Y13)=={unpack(S13)} and set(Y15)=={unpack(S15)}
V13=direct(unpack(S13),13)
assert V13==(F(-15940303,17031168000),F(7,73728))  # Independent q13/2 full table.
V15=plus(combine(15,X15),V13,Y13[unpack(S13)]);V17=plus(combine(17,X17),V15,Y15[unpack(S15)])
print("CHAIN VALUES",V13,V15,V17,flush=True)
finals={}
for t,X,Y in T:
 Y0=next(iter(Y.values()))
 assert list(Y)==[unpack(S17)]
 V=plus(combine(19,X),V17,Y0)
 EXPECTED={
  "2299929924":(F(17902944270105481,25926268465541283840000),F(-33421,479157288960)),
  "2299929933":(F(-165603551613904819,9722350674577981440000),F(310129,179683983360)),
  "2299939932":(F(-3791091782588183,1620391779096330240000),F(7103,29947330560))}
 assert V==EXPECTED[t]
 finals[t]=V
 print("ACTUAL",t,V,flush=True)
allmins={n:(len(W),min(cut(a,n) for a in W)) for n,W in RAW.items()}
assert all(x>0 for c,x in allmins.values())
print("CHAIN ALL CUTS",allmins,flush=True)

from itertools import product
cycle={(0,1),(1,2),(2,3),(3,4),(0,4)}
orbits=set()
for tail in product(range(1,10),repeat=4):
 z=12-sum(tail)
 if not 1<=z<=9:continue
 J=iter(tail+(z,))
 a=tuple(9 if e in cycle else next(J) for e in E)
 if converges(a,19) and min(deficits(a,19))>0:orbits.add(orbit(a))
assert len(orbits)==38
assert {label(a) for a in orbits if kind(a,19)!="inverse"}==set(finals)
for a in sorted(orbits):
 if label(a) not in finals:finals[label(a)]=evaluate(a,19,True)[0]
body=''.join(f"{s}\t{w[0]}\t{w[1]}\n" for s,w in sorted(finals.items()))
digest=sha256(body.encode()).hexdigest()
assert digest=="5fe3ba8adf837aaa199330cc1e0d3e9844196034e4fd874ffd6b6be9fc632310"
print("ALL 38 C5 VALUES SHA",len(finals),digest,flush=True)
print(body,end="")
