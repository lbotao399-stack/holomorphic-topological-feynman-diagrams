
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

from math import gcd
from itertools import combinations
from k5_q15_geometry import orbit,converges
def line(m,p):
    return (2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m)
def tog(a):
    b=list(a);b[2]+=1;b[3]-=1;return tuple(b)
moves=tuple((r,u) for r,x in enumerate(E) for u,y in enumerate(E) if r!=u and set(x)&set(y))

from k5_q7 import COTREES
def local(U,want):
    X=[({b:F(c) for b,c in r.items() if c},{i:F(1)}) for i,r in enumerate(U) if r]
    H=set(b for r,z in X for b in r if b not in want)
    def add(A,B,s):
        for a,b in B.items():
            x=A.get(a,F(0))+s*b
            if x:A[a]=x
            elif a in A:del A[a]
    while H:
        a=min(H,key=lambda a:(sum(a in r for r,z in X),a));H.remove(a)
        cand=[(len(r),i) for i,(r,z) in enumerate(X) if a in r]
        if not cand:continue
        _,i=min(cand);R,Z=X.pop(i);w=R[a]
        for r,z in X:
            if a in r:
                coeff=-r[a]/w;add(r,R,coeff);add(z,Z,coeff)
    return [(r,z) for r,z in X if r]
def sparse(a,n):
    R=[Counter() for _ in range(11)]
    for C in COTREES:
        y=tuple(x+(i in C) for i,x in enumerate(a));assert converges(y,n)
        if min(d(y,n))<=0:continue
        b=orbit(y);R[10][b]+=1
        for j in C:R[j][b]+=1
    return R
for m in range(3,10):
 n=2*m+1
 for p in range(1,m//2+1):
    a=line(m,p);b=tog(a);A,B=map(orbit,(a,b))
    pool=set()
    for y in (A,B):
        for C in COTREES:
            x=tuple(w-(i in C) for i,w in enumerate(y))
            if converges(x,n-2) and min(d(x,n-2))<=0:pool.add(orbit(x))
    W=set();hits=[]
    for u in sorted(pool):
        for r,z in local(sparse(u,n),{A,B}):
            x,y=r.get(A,F(0)),r.get(B,F(0));q=x or y
            W.add((x/q,y/q))
            if x!=y:hits.append((u,r,z))
    print("MARKED DIRECT-ONLY PAIR",n,p,"parents",len(pool),"lines",sorted(W),"independent of sum",len(hits),flush=True)
    if hits: print("MARKED WITNESS",min(hits,key=lambda h:len(h[2])),flush=True)
