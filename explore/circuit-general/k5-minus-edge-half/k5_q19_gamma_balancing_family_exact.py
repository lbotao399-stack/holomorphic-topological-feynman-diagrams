
from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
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

from fractions import Fraction as F
def cuts():
 L=[]
 for mask in range(1,(1<<10)-1):
  A=[i for i in range(10) if mask>>i&1];uf=list(range(5));rk=0
  def grab(k):
   while uf[k]!=k:k=uf[k]
   return k
  for i in A:
   v,j=E[i];v,j=grab(v),grab(j)
   if v!=j:rk+=1;uf[v]=j
  L.append((A,len(A)-rk))
 assert len(L)==1022
 return L
P=cuts()
def full(a,n,v,j):
 f=POS[tuple(sorted((v,j)))]
 R=rel(a,n,v,j)
 assert R is not None
 U=Counter(dict(R[1]));U[a]+=R[0]
 V=[a]
 for k in range(5):
  if k in (v,j):continue
  r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
  for u in (f,t):
   y=list(a);y[r]-=1;y[u]+=1;V.append(tuple(y))
 assert len(V)==7
 margin=min(2*sum(y[i] for i in S)-n*h for y in V for S,h in P)
 assert margin>0
 return U,margin

from pathlib import Path
from collections import deque
from fractions import Fraction as F
import sys
D19={
tuple(map(int,"1289889282")):(F(4286294737,9592728924979200),-F(1726856703,38280596832649216)),
tuple(map(int,"1289899281")):(-F(8949931,120916751155200),F(184041,18691697672192)),
tuple(map(int,"1289989272")):(F(4286294737,8393637809356800),-F(1726856703,33495522228568064)),
tuple(map(int,"2288828829")):(-F(1300068741941,5180073619488768000),F(304219773,11962686510202880)),
tuple(map(int,"2279828829")):(-F(10274756209,40289461484912640),F(17320069481,669910444571361280)),
tuple(map(int,"2288828739")):(-F(14148896087,61667543089152000),F(4449662063,191402984163246080))}

D19.update({
 tuple(map(int,"2288837739")):(-F(1583513921711,863345603248128000),F(14450391857,77757462316318720)),
 tuple(map(int,"2279837829")):(-F(14148896087,53959100203008000),F(635666009,23925373020405760))
})
seed=Path(sys.argv[1]).read_bytes()
assert sha256(seed).hexdigest()=="596f14997449cbd3cee8cbd86a25e16d8ab33635eb3c1ebd64204e0991fb1d62"
P0={tuple(map(int,a)) for a in seed.decode().split()}
moves=tuple((r,u) for r,x in enumerate(E) for u,y in enumerate(E) if r!=u and set(x)&set(y))
pool=set(P0)
for a in sorted(P0):
    for r,u in moves:
        if a[r]<=1 or a[u]>=9:continue
        b=list(a);b[r]-=1;b[u]+=1;b=tuple(b)
        if converges(b,19):pool.add(orbit(b))
print("GAMMA FAMILY ROOT POOL",len(pool),flush=True)
G=defaultdict(list)
one=[]
for a in sorted(pool):
 for v in range(5):
  for j in range(5):
   if v==j:continue
   u=rel(a,19,v,j)
   if u is None:continue
   c,R=u;k=Counter(dict(R));k[a]+=c
   X=sorted((b,w) for b,w in k.items() if w and min(d(b,19))>0)
   if len(X)==1:one.append((X[0],(a,v,j)))
   if len(X)!=2:continue
   (b,p),(z,q)=X
   if b in P0 and z in P0:
       G[b].append((z,p,q,(a,v,j)));G[z].append((b,q,p,(a,v,j)))
seen=set(D19);Q=deque(sorted(D19));pre={}
while Q:
    a=Q.popleft()
    for b,p,q,s in sorted(G[a],key=lambda q:(q[0],q[3])):
       if b in seen:continue
       seen.add(b);Q.append(b);pre[b]=(a,p,q,s)
print("GAMMA NUMERIC GRAPH",len(G),len(seen),"singleton controls",len(one),flush=True)
want=[tuple(map(int,a)) for a in ("2288837649","2279846739","2288846559","2279855649")]
for a in want:
    X=[];b=a
    while b in pre:
        y,p,q,s=pre[b];X.append((b,y,p,q,s));b=y
    print("GAMMA FAMILY PATH",a,"reachable",a in seen,"length",len(X),"recipe",list(reversed(X)),flush=True)

from functools import lru_cache
from k5_nonpositive_deficit_examples import calculate
@lru_cache(None)
def aff(b):
    if b in D19:return {b:F(1)}
    a,p,q,(c,v,j)=pre[b]
    R,margin=full(c,19,v,j)
    assert {z:w for z,w in R.items() if w and min(d(z,19))>0}=={a:p,b:q}
    U={z:-F(p,q)*w for z,w in aff(a).items()}
    for z,w in R.items():
        if z not in (a,b) and w:U[z]=U.get(z,F(0))-F(w,q)
    return {z:w for z,w in U.items() if w}
@lru_cache(None)
def exact(a):
    if a in D19:return D19[a]
    ds=d(a,19);assert min(ds)<=0
    k,_,c,w=min((-ds[w],-sum(ds[i]>0 for i in range(5) if i not in(c,w)),c,w)
                for c in range(5) for w in range(5) if c!=w and ds[w]<=0)
    return calculate(a,c,w,k,19)
manifest=[]
for y in want:
    U=aff(y);z=tuple(sum((w*exact(b)[i] for b,w in U.items()),F(0)) for i in (0,1))
    print("GAMMA CASE VALUE","".join(map(str,y)),"rhs terms",len(U),z,flush=True)
    for a,c in sorted(U.items()):manifest.append(f"{''.join(map(str,y))}\t{''.join(map(str,a))}\t{c}\n")
for j in (0,2):
    a,b=want[j:j+2];R=aff(b).copy()
    for c,w in aff(a).items():R[c]=R.get(c,F(0))-F(8,7)*w
    R={a:c for a,c in R.items() if c}
    diff=tuple(sum((w*exact(b)[i] for b,w in R.items()),F(0)) for i in (0,1))
    print("GAMMA FAMILY DEFECT","".join(map(str,a)),"".join(map(str,b)),"residual terms",len(R),"pair",diff,flush=True)
z=''.join(manifest);print("GAMMA FAMILY MANIFEST SHA",sha256(z.encode()).hexdigest(),flush=True)
print("GAMMA FAMILY MANIFEST BEGIN\n"+z+"GAMMA FAMILY MANIFEST END",flush=True)

expected={
 "2288837649":(-F(56018104063,12333508617830400),F(229015093405,497647758824439808)),
 "2279846739":(-F(56018104063,10791820040601600),F(32716441915,62205969853054976)),
 "2288846559":(-F(203270015833,12333508617830400),F(537715744405,322007373356990464)),
 "2279855649":(-F(203270015833,10791820040601600),F(76816534915,40250921669623808))
}
assert sha256(z.encode()).hexdigest()=="1f789aecac3f72b2ff13b6d504cc23ca041b7eb45c37232dcf5b2cfd70dcee2f"
for label,out in expected.items():
 u=tuple(map(int,label))
 assert tuple(sum((w*exact(a)[i] for a,w in aff(u).items()),F(0)) for i in (0,1))==out
for a,b in (("2288837649","2279846739"),("2288846559","2279855649")):
 assert expected[b]==tuple(F(8,7)*x for x in expected[a])
