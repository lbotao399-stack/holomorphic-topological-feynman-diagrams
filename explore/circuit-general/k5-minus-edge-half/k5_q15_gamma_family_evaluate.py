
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

m=7;n=15
targets={orbit(u) for p in range(1,m//2+1) for u in (line(m,p),tog(line(m,p)))}
def parents(X):
 C=set()
 for t in X:
    for M in COTREES:
       a=tuple(x-(i in M) for i,x in enumerate(t))
       if converges(a,n-2):C.add(orbit(a))
 return C
S=parents(targets)
R={}
from hashlib import sha256
from time import monotonic
from math import gcd
start=monotonic()
def norm(X):
 A=sorted((a,c) for a,c in X.items() if c)
 if not A:return (),F(1)
 L=gcd(*(c for a,c in A));L*=1 if A[0][1]>0 else -1
 return tuple((a,c//L) for a,c in A),F(1,L)
for a in sorted(S):
 for j,X in enumerate(sparse(a,n)):
    r,w=norm(X)
    if r:R.setdefault(r,(("mark",a,j),w))
H={a for r in R for a,c in r}
print("Q15 FAMILY",["".join(map(str,a)) for a in sorted(targets)],"LOWER SOURCES",len(S),"raw rows",len(R),"columns",len(H),flush=True)
print("Q15 SHAPE COUNTS",Counter(tuple(sorted(d(a,n))) for a in H).most_common(10),flush=True)

from resource import getrusage,RUSAGE_SELF
import heapq
from functools import lru_cache
P0=set(H)
moves=tuple((r,u) for r,x in enumerate(E) for u,y in enumerate(E) if r!=u and set(x)&set(y))
for a in sorted(H):
 for r,u in moves:
    if a[r]<2 or a[u]>=m:continue
    b=list(a);b[r]-=1;b[u]+=1;b=tuple(b)
    if converges(b,n):P0.add(orbit(b))
assert len(P0)<30000
print("Q15 STRICT POSITION ROOTS",len(P0),flush=True)
for a in sorted(P0):
 for v in range(5):
  for j in range(5):
   if v==j:continue
   f=POS[tuple(sorted((v,j)))]
   if any(a[e]>=m for e in INC[j]) or any(a[POS[tuple(sorted((v,k)))]]<2 for k in range(5) if k not in (v,j)):continue
   u=rel(a,n,v,j)
   if u is None:continue
   c,T=u;W=Counter(dict(T));W[a]+=c
   D={a:c for a,c in W.items() if c and min(d(a,n))>0}
   if D and set(D)<=H:
    q,w=norm(D);R.setdefault(q,(("position",a,v,j),w))
print("Q15 SCOPED MATRIX",len(R),len(H),sha256(''.join(repr((r,t))+'\n' for r,t in sorted(R.items())).encode()).hexdigest(),flush=True)
entries=sorted(R.items());A=[dict(r) for r,t in entries];I={a:set() for a in H}
for i,r in enumerate(A):
 for a in r:I[a].add(i)
node=list(range(len(A)));dag=[]
HP=[(len(x),a) for a,x in I.items() if x and a not in targets];heapq.heapify(HP);ranks=0
while HP:
    c,a=heapq.heappop(HP)
    if not I[a] or len(I[a])!=c:continue
    p=min(I[a],key=lambda i:(len(A[i]),i));w=A[p][a];Qs=sorted(I[a]-{p});changes=set(A[p])
    for b in A[p]:I[b].remove(p)
    for i in Qs:
        r=A[i];c=r[a];g=gcd(w,c);eta=w//g;xi=-c//g
        z={b:eta*q for b,q in r.items()}
        for b,q in A[p].items():z[b]=z.get(b,0)+xi*q
        z={b:q for b,q in z.items() if q};assert a not in z
        if z:
            g=gcd(*z.values())
            if g!=1:z={b:q//g for b,q in z.items()}
            dag.append((node[i],node[p],F(eta,g),F(xi,g)))
            node[i]=len(entries)+len(dag)-1
        for b in r.keys()-z.keys():I[b].remove(i);changes.add(b)
        for b in z.keys()-r.keys():I[b].add(i);changes.add(b)
        A[i]=z
    A[p]={};ranks+=1
    for b in changes:
        if I[b] and b not in targets:heapq.heappush(HP,(len(I[b]),b))
    if ranks%200==0:
        fill=sum(map(len,A));rss=getrusage(RUSAGE_SELF).ru_maxrss
        if fill>600000 or len(dag)>600000 or rss>800000:raise ArithmeticError("bounded exact rank cap")
live=[(i,r) for i,r in enumerate(A) if r]
assert all(set(r)<=targets for i,r in live)
def epiv(rows):
 B={}
 def plus(D,U,c):
    for a,b in U.items():
       v=D.get(a,F(0))+c*b
       if v:D[a]=v
       elif a in D:del D[a]
 for i,row in rows:
    r={a:F(z) for a,z in row.items()};W={i:F(1)}
    for a,(U,V) in B.items():
       if a in r:
          c=r[a];plus(r,U,-c);plus(W,V,-c)
    if not r:continue
    a=min(r);c=r[a];r={b:w/c for b,w in r.items()};W={b:w/c for b,w in W.items()}
    for b,(z,x) in B.items():
       if a in z:
          c=z[a];plus(z,r,-c);plus(x,W,-c)
    B[a]=r,W
 return B
B=epiv(live)
print("Q15 EXACT TARGET QUOTIENT","base pivots",ranks,"target rank",len(B),"rows",[r for r,w in B.values()],flush=True)
WIT={}
for a,(r,W) in sorted(B.items()):
    if len(r)!=1:continue
    Q=defaultdict(F);D=defaultdict(F)
    for i,x in W.items():Q[node[i]]+=x
    while Q:
      k=max(Q);x=Q.pop(k)
      if not x:continue
      if k<len(entries):D[k]+=x
      else:
       x0,y0,e,f=dag[k-len(entries)];Q[x0]+=x*e;Q[y0]+=x*f
    X=Counter();rec={}
    for k,x in D.items():
       if not x:continue
       r,(tag,z)=entries[k]
       for b,c in r:X[b]+=x*c
       rec[tag]=x*z
    assert {b:c for b,c in X.items() if c}=={a:F(1)}
    WIT[a]=rec
    print("Q15 EXACT TARGET RECIPE",a,"rows",len(rec),flush=True)


import sys
from pathlib import Path
import numpy as np
from functools import lru_cache
RAW=set()
@lru_cache(None)
def mark_full(a):
    RAW.add((13,a))
    D=[Counter() for _ in range(11)]
    for C in COTREES:
        b=tuple(x+(i in C) for i,x in enumerate(a));assert converges(b,15)
        RAW.add((15,b));t=orbit(b);D[10][t]+=1
        for e in C:D[e][t]+=1
    return D
@lru_cache(None)
def pos_full(a,v,j):
    R=rel(a,n,v,j);assert R is not None
    c,P=R;Z=Counter(dict(P));Z[a]+=c;RAW.add((15,a))
    f=POS[tuple(sorted((v,j)))]
    for k in range(5):
        if k in (v,j):continue
        r=POS[tuple(sorted((v,k)))];u=POS[tuple(sorted((j,k)))]
        for s in (f,u):
            b=list(a);b[r]-=1;b[s]+=1;RAW.add((15,tuple(b)))
    return Z
RX={};U=set();markedLower=set()
for a,W in sorted(WIT.items()):
    X=Counter();Y=Counter()
    for key,z in sorted(W.items()):
        kind,b,*v=key
        if kind=="position":P=pos_full(b,*v)
        else:
            i=v[0];P=mark_full(b)[i]
            Y[b]+=z*(F(1) if i==10 else F(2*b[i],13))
        for u,c in P.items():X[u]+=z*c
    assert {b:c for b,c in X.items() if c and min(d(b,n))>0}=={a:F(1)}
    RX[a]=({b:c for b,c in Y.items() if c},{b:-c for b,c in X.items() if c and b!=a})
    lower,dir=RX[a];markedLower.update(lower);U.update(dir)
    print("Q15 PHYSICAL RHS",''.join(map(str,a)),"lower",len(lower),"direct upper",len(dir),flush=True)
print("Q15 RHS UNION",len(markedLower),len(U),"uncombined geometry tuples",len(RAW),"deficit histogram",dict(Counter(min(d(a,n)) for a in U)),flush=True)
# Independent brute strict proper-cut tests, vectorized across integer tuples.
P=cuts()
assert len(P)==1022
M=np.zeros((10,1022),dtype=np.int16)
for j,(S,c) in enumerate(P):
    for i in S:M[i,j]=2
cycles=np.array([c for S,c in P],dtype=np.int16)
mins={}
for n0 in (13,15):
 P0=[a for q,a in RAW if q==n0]
 assert all(sum(a)==3*n0 and min(a)>0 for a in P0)
 m0=min(int((np.array(P0[i:i+300],dtype=np.int16)@M-n0*cycles).min()) for i in range(0,len(P0),300))
 assert m0>0;mins[n0]=(m0,len(P0))
print("Q15 INDEPENDENT ALL 1022 CUTS",mins,flush=True)
recipe=''.join(''.join(map(str,a))+'\t'+repr(t)+'\t'+str(c)+'\n' for a,V in sorted(WIT.items()) for t,c in sorted(V.items()))
rhs=''.join(''.join(map(str,a))+'\t'+str(n0)+'\t'+''.join(map(str,b))+'\t'+str(c)+'\n'
            for a,(V,W) in sorted(RX.items()) for n0,Z in ((13,V),(15,W)) for b,c in sorted(Z.items()))
print("Q15 RECIPE SHA",len(recipe),sha256(recipe.encode()).hexdigest(),"RHS",len(rhs),sha256(rhs.encode()).hexdigest(),flush=True)
if "--emit" in sys.argv:
 from base64 import b64encode
 from zlib import compress
 for k,z in (("RECIPE",recipe),("RHS",rhs)):print("Q15_"+k+"_ZLIB "+b64encode(compress(z.encode(),9)).decode(),flush=True)


import csv
from k5_q15_gamma_cached_direct import terms,context
from k5_nonpositive_deficit_examples import calculate
from multiprocessing import get_context
from pathlib import Path
import sys
Q13=Path(sys.argv[1]).read_bytes()
assert sha256(Q13).hexdigest()=="ffc34add543436fc24d13a867d0da60cd75f91aaa2114b6208ac57943f9be450"
T13={tuple(map(int,col[0])):tuple(map(F,col[1:])) for row in Q13.decode().splitlines()[1:] for col in (row.split("\t"),)}
assert len(T13)==17979 and markedLower<=T13.keys()
# Cold comparison with the established general direct evaluator, one per k.
for k in (0,1,2):
    a=min(a for a in U if min(d(a,15))==-k)
    ds=d(a,15)
    k0,_,c,w=min((-ds[w],-sum(ds[i]>0 for i in range(5) if i not in(c,w)),c,w)
       for c in range(5) for w in range(5) if c!=w and ds[w]<=0)
    A=terms(a);B=calculate(a,c,w,k0,15)
    assert A==B
    print("Q15 CACHED DIRECT CONTROL",k,a,A,flush=True)
G=defaultdict(list)
for a in sorted(U):
    beta,k,stars,dr=context(a)
    G[k,stars].append(a)
print("Q15 NUMERIC CONTEXT GROUPS",len(G),Counter(k for k,stars in G),flush=True)
def evalgroup(A):
    return tuple((a,terms(a)) for a in A)
allval={};count=0
with get_context("fork").Pool(3) as pool:
    for B in pool.imap_unordered(evalgroup,[G[k] for k in sorted(G)],chunksize=1):
        allval.update(B);count+=1
        if count%30==0:print("Q15 DIRECT EXACT PROGRESS",count,len(allval),"of",len(U),flush=True)
assert set(allval)==U
Q={}
for a,(VV,WW) in sorted(RX.items()):
    Q[a]=tuple(sum((x*T13[b][i] for b,x in VV.items()),F(0))+sum((x*allval[b][i] for b,x in WW.items()),F(0)) for i in (0,1))
    print("Q15 EXACT PI PAIR","".join(map(str,a)),Q[a],flush=True)
def line(m,p):
    return (2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m)
for p in range(1,4):
    a=line(7,p);b=list(a);b[2]+=1;b[3]-=1;b=tuple(b);A,B=map(orbit,(a,b))
    r=tuple(y-F(6,5)*x for x,y in zip(Q[A],Q[B]))
    print("Q15 GAMMA DEFECT",p,A,B,r,flush=True)
