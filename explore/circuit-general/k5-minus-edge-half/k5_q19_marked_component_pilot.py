
from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
ROWS_NON3={};ROWS_NON2={};ACTIVE_ROWS=ROWS_NON3
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def stars(n,r):
    m=(n-1)//2;h=n-4*r
    assert h>=r and h<=m
    for u in product(range(1,m+1),repeat=4):
        if sum(u)!=n+h:continue
        s=[n+r-x for x in u]
        z0=(s[0]+s[1]+s[2]-s[3])//2
        assert 2*z0==s[0]+s[1]+s[2]-s[3]
        for x,y in product(range(1,m+1),repeat=2):
            z=z0-x-y
            a=(x,y,s[0]-x-y,u[0],z,s[1]-x-z,u[1],s[2]-y-z,u[2],u[3])
            if converges(a,n):
                assert d(a,n)==(r,r,r,r,h)
                yield a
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
    answer=D,tuple(sorted((b,c) for b,c in R.items() if c))
    rr=R.copy();rr[a]+=D
    body=tuple(sorted((b,c) for b,c in rr.items() if c and min(d(b,n))>0))
    if body:ACTIVE_ROWS.setdefault(body,(a,v,j))
    return answer
def run(n,r):
    h=n-4*r;pool={orbit(a) for a in stars(n,r)};H=sha256();C=Counter();W=[]
    for a in sorted(pool):
        dd=d(a,n)
        for j in range(5):
            if dd[j]!=h:continue
            for v in range(5):
                if v==j:continue
                P=rel(a,n,v,j)
                if P is None:continue
                D,R=P
                low=tuple(sorted((r-1,r,r,r,h+1)))
                assert all(tuple(sorted(d(b,n)))==low for b,c in R)
                W.append((a,v,j,D,R));C[len(R)]+=1
                H.update(repr(W[-1]).encode()+b'\n')
    done={a for a,*_ in W}
    print("STRUCTURAL",n,r,h,"domain",len(pool),"admissible",len(done),"rows",len(W),"widths",dict(C),"SHA256",H.hexdigest(),flush=True)
    if W:
        demo=min(W,key=lambda w:(len(w[-1]),w))
        print("EXAMPLE",demo,flush=True)
    return pool,done,W

def census_profile(n,p):
    m=(n-1)//2
    for u in product(range(1,m+1),repeat=4):
        if sum(u)!=n+p[4]:continue
        s=[n+r-x for r,x in zip(p,u)]
        z0=(s[0]+s[1]+s[2]-s[3])//2
        assert 2*z0==s[0]+s[1]+s[2]-s[3]
        for x,y in product(range(1,m+1),repeat=2):
            z=z0-x-y
            a=(x,y,s[0]-x-y,u[0],z,s[1]-x-z,u[1],s[2]-y-z,u[2],u[3])
            if converges(a,n):
                assert d(a,n)==p
                yield a
n=19
P,Q,R=run(19,3)
baseq={}
for a,v,j,D,R in sorted(R,key=lambda w:(len(w[-1]),w)):
    baseq.setdefault(a,(a,v,j,D,R))
def makebridges(profile,pairfields):
  W={};seen=set()
  for a in sorted({orbit(a) for a in census_profile(n,profile)}):
    dd=d(a,n);j=dd.index(2)
    for v in range(5):
      if dd[v]!=3:continue
      r=rel(a,n,v,j)
      if r is None:continue
      D,U=r
      O=[(b,c) for b,c in U if min(d(b,n))==3]
      assert len(O)==2 and O[0][1]==O[1][1]
      Z={tuple(sorted(d(b,n))):(b,c) for b,c in O}
      X,Y=(Z[k][0] for k in pairfields)
      if X not in W:W[X]={}
      t=(a,v,j,D,U)
      if Y not in W[X] or (len(U),t)<(len(W[X][Y][-1]),W[X][Y]):W[X][Y]=t
  return W
p0=(3,3,3,3,7);p1=(3,3,3,4,6);p2=(3,3,3,5,5)
B=makebridges((2,3,3,4,7),(p0,p1))
C=makebridges((2,3,3,5,6),(p1,p2))
L1={y:(baseq[x],B[x][y]) for x in sorted(B) if x in baseq for y in sorted(B[x])}
L2={z:L1[y]+(C[y][z],) for y in sorted(C) if y in L1 for z in sorted(C[y])}
print("BRIDGES",sum(map(len,B.values())),sum(map(len,C.values())), "RECOVERED",len(L1),len(L2))
for M in (L1,L2):
 if M:
    x=min(M,key=lambda b:(sum(len(t[-1]) for t in M[b]), b))
    print("WITNESS",x,M[x],flush=True)

from collections import deque
G=defaultdict(set)
for Z in (B,C):
 for a,Vs in Z.items():
  for b in Vs:G[a].add(b);G[b].add(a)
D={a:0 for a in sorted(baseq)}
K=deque(D)
while K:
 a=K.popleft()
 for b in sorted(G[a]):
  if b not in D:D[b]=D[a]+1;K.append(b)
print("ALL ANCHORED graph vertices",len(G),"forced",len(D),"depths",sorted(Counter(D.values()).items()),flush=True)
for pp in (p0,p1,p2):
 U=sorted(a for a in D if tuple(sorted(d(a,n)))==pp)
 z=''.join(''.join(map(str,a))+'\n' for a in U)
 print("ANCHORED PROFILE",pp,len(U),sha256(z.encode()).hexdigest(),flush=True)

for pp in (p0,p1,p2):
 F={orbit(a) for a in census_profile(n,pp)}
 Z=sorted(a for a in F if a not in D)
 print("MIN3 DOMAIN",pp,len(F),"missed",len(Z),"first",Z[:3],flush=True)

fixed=set(D);recovered=[]
domain={orbit(a) for pp in (p0,p1,p2) for a in census_profile(n,pp)}
W=domain-fixed
def move(a,d,e):
 b=list(a);b[d]-=1;b[e]+=1;return tuple(b)
moves=tuple((x,y) for x,E1 in enumerate(E) for y,E2 in enumerate(E) if x!=y and set(E1)&set(E2))
roots=set(W)
for a in sorted(W):
 for r,u in moves:
  s=move(a,r,u)
  if converges(s,n):roots.add(orbit(s))
assert len(roots)<12000
R=[]
for a in sorted(roots):
 for v in range(5):
  for j in range(5):
   if v==j:continue
   r=rel(a,n,v,j)
   if r is None:continue
   d0,Ps=r;c=Counter(dict(Ps));c[a]+=d0
   X={x:w for x,w in c.items() if w and min(d(x,n))>=3}
   if len(X)>0 and set(X)<=domain:R.append(((a,v,j,d0,Ps),X))
print("SMALL residual closure",len(roots),len(R),flush=True)
for wave in range(7):
 S={}
 for t,X in R:
  Q=[a for a in X if a not in fixed]
  if len(Q)==1:S.setdefault(Q[0],t)
 if not S:break
 for a,t in sorted(S.items()):
  if a==tuple(map(int,"1489894194")):print("LAST P0",wave,t,flush=True)
 fixed.update(S);recovered.append(len(S))
 print("RESIDUAL closure wave",wave,len(S),Counter(tuple(sorted(d(a,n))) for a in S),flush=True)
print("FINAL MIN3",len(fixed),len(domain-fixed),recovered,flush=True)

left=sorted(domain-fixed)
G={tuple((a,X[a]) for a in left if a in X) for s,X in R}
print("LAST TWO",["".join(map(str,a)) for a in left],"projected nonzero rows",sorted(r for r in G if r),flush=True)
for depth,pp in enumerate((p0,p1,p2)):
 witnesses=sorted(a for a in fixed if tuple(sorted(d(a,n)))==pp)
 body=''.join(''.join(map(str,a))+'\n' for a in witnesses)
 print("FINAL PROFILE",pp,len(witnesses),sha256(body.encode()).hexdigest(),flush=True)

F3=set(fixed)
ACTIVE_ROWS=ROWS_NON2
from collections import deque
n=19
G=defaultdict(set);A={};stat=Counter();EVID={}
for h,k in ((5,9),(6,8),(7,7)):
 profile=(1,2,2,h,k);rooted=Counter();R=set()
 for a in sorted({orbit(a) for a in census_profile(n,profile)}):
  dd=d(a,n);j=dd.index(1)
  for v in range(5):
   if dd[v]!=2:continue
   r=rel(a,n,v,j)
   if r is None:continue
   D,U=r
   O=tuple((b,c) for b,c in U if min(d(b,n))>=2);assert len(O) in (1,2)
   if len(O)==1:
    b,c=O[0]
    A.setdefault(b,(a,v,j,D,U))
    rooted[1]+=1
   else:
    (x,c),(y,z)=O;assert c==z
    edge=tuple(sorted((x,y)));R.add(edge);rooted[2]+=1
    if edge not in EVID or len(U)<len(EVID[edge][-1]):EVID[edge]=(a,v,j,D,U)
 for x,y in R:G[x].add(y);G[y].add(x)
 print("MIN2 edges",profile,dict(rooted),len(R),flush=True)
forced=set(A);done=set();odd=anchored=free=0
for a in sorted(G):
 if a in done:continue
 C={a:0};W=deque([a]);oddCycle=False
 while W:
  x=W.popleft()
  for y in sorted(G[x]):
   if y in C:
    if C[y]==C[x]:oddCycle=True
   else:
    C[y]=1-C[x];W.append(y)
 done.update(C)
 inA=bool(set(C)&A.keys())
 if oddCycle:odd+=1
 if inA:anchored+=1
 if not (oddCycle or inA):free+=1
 else:forced.update(C)
print("MIN2 graph",len(G),"anchors",len(A),"forced",len(forced),"odd comps",odd,"anchored comps",anchored,"free comps",free,flush=True)
for p in ((2,2,2,4,9),(2,2,2,5,8),(2,2,2,6,7)):
 L={orbit(a) for a in census_profile(n,p)};F=sorted(L&forced)
 body=''.join(''.join(map(str,a))+'\n' for a in F)
 print("MIN2 profile",p,"full",len(L),"forced",len(F),"SHA256",sha256(body.encode()).hexdigest(),flush=True)

tri=[]
for x in sorted(G):
 for y in sorted(G[x]):
  if y<=x:continue
  for z in sorted(G[x]&G[y]):
   if z<=y:continue
   W=[EVID[tuple(sorted(e))] for e in ((x,y),(x,z),(y,z))]
   tri.append((sum(len(w[-1]) for w in W),x,y,z,W))
print("TRIANGLES",len(tri))
if tri:print("MIN TRIANGLE",min(tri),flush=True)


from fractions import Fraction as Q
from collections import defaultdict
from hashlib import sha256
from time import monotonic
# The seed file is either the 10-digit newline manifest or its compressed base64.
import sys
from pathlib import Path
from zlib import decompress
from base64 import b64decode
p=Path(sys.argv[1]).read_bytes().strip()
if b"\n" not in p:p=decompress(b64decode(p))
p=p.rstrip()+b"\n"
pin=sha256(p).hexdigest()
assert pin=="251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45"
seeds={tuple(map(int,s)) for s in p.decode().split()}
assert len(seeds)==31220 and all(min(d(a,19))>0 and converges(a,19) for a in seeds)
print("ACTUAL SEEDS",len(seeds),pin,"geometry",len(F3),len(forced),flush=True)
F2=set(forced)
print("INITIAL OVERLAP",len(seeds & F3),len(seeds & F2),"nonoverlap",len(F3-seeds),len(F2-seeds),flush=True)
def close(rows, known0, cap):
 known=set(known0); observed=[]
 for wave in range(cap):
    one={};G=defaultdict(list)
    for r,t in sorted(rows.items()):
        R=[(a,c) for a,c in r if a not in known]
        if len(R)==1:one.setdefault(R[0][0],(t,r,R[0][1]))
        if len(R)==2:
            (a,c),(b,e)=R
            G[a].append((b,-Q(c,e)));G[b].append((a,-Q(e,c)))
    anchors=set(one);good=set(anchors);seen=set();cycles=0;anchored=0
    for a in sorted(G):
        if a in seen:continue
        rat={a:Q(1)};xs=[a];bad=False
        for x in xs:
            for y,c in G[x]:
                z=rat[x]*c
                if y not in rat:rat[y]=z;xs.append(y)
                elif rat[y]!=z:bad=True
        seen.update(rat)
        anc=bool(set(rat)&anchors)
        if bad:cycles+=1
        if anc:anchored+=1
        if bad or anc:good.update(rat)
    new=good-known
    print("ACTUAL WAVE",wave,len(new),"first lowers min2/min3",len(new&F2),len(new&F3),
          "singletons",len(one),"cycle/anchored",cycles,anchored,flush=True)
    if not new:break
    for f in (F2,F3):
        zz=sorted(new&f&one.keys())
        if zz:
            print("ACTUAL SINGLE ORIGINAL",zz[0],one[zz[0]],flush=True)
    known.update(new);observed.append(len(new))
    if len(known)>75000:raise ArithmeticError("bounded checkpoint exceeded")
 return known
ROWS=ROWS_NON2|ROWS_NON3
print("ROW TABLE",len(ROWS_NON2),len(ROWS_NON3),len(ROWS),flush=True)
digest=sha256(''.join(repr((r,t))+'\n' for r,t in sorted(ROWS.items())).encode()).hexdigest()
print("ROW_TABLE_SHA",digest,flush=True)
K=close(ROWS,seeds,8)
print("ACTUAL NEW TOTAL",len(K-seeds),"from min2",len((K-seeds)&F2),"from min3",len((K-seeds)&F3),flush=True)
for name,G in (("MIN2",F2),("MIN3",F3),("TOTAL",K-seeds)):
 R=sorted((K-seeds)&G)
 body=''.join(''.join(map(str,a))+'\n' for a in R)
 print("ACTUAL NEW SHA",name,len(R),sha256(body.encode()).hexdigest(),flush=True)
 if len(R)<=150:print("ACTUAL NEW LABELS",name," ".join(body.split()),flush=True)



from collections import deque
root=tuple(map(int,"1299968274"))
G=defaultdict(list)
for r,t in sorted(ROWS.items()):
 U=tuple((a,c) for a,c in r if a not in K)
 if len(U)==2:
    (a,c),(b,e)=U;G[a].append((b,-Q(c,e),t,r,c,e));G[b].append((a,-Q(e,c),t,r,e,c))
RAT={root:Q(1)};PRE={};dq=deque([root])
while dq:
 a=dq.popleft()
 for b,f,t,r,c,e in G[a]:
    if b in RAT:assert RAT[b]==RAT[a]*f
    else:RAT[b]=RAT[a]*f;PRE[b]=(a,t,r,c,e);dq.append(b)
T=set(RAT)
print("PRIMARY COMPONENT ratios",len(T),[(a,RAT[a]) for a in sorted(T)],flush=True)
assert len(T)==32
from k5_q7 import COTREES
LOW={a for a in T if min(d(a,19))==1}
assert len(LOW)==13
L=defaultdict(set)
for a in LOW:
 for C in COTREES:
  b=tuple(x-(i in C) for i,x in enumerate(a))
  if converges(b,17):L[orbit(b)].add(a)
assert len(L)==222
from fractions import Fraction as F
PILOT={};hit=[];defStats=Counter()

def vectors(a):
    R=[Counter() for _ in range(11)]
    for C in COTREES:
        b=tuple(x+(i in C) for i,x in enumerate(a))
        assert converges(b,19)
        y=orbit(b);R[10][y]+=1
        for j in C:R[j][y]+=1
    return R
def prune(R):
    return {b:F(c) for b,c in R.items() if c and b not in K and min(d(b,19))>0}
def ratio(a,j):return F(1) if j==10 else F(2*a[j],17)

def show(a,W,N,label):
    assert set(N)<=T and any(N.values())
    val=sum((c*RAT[b] for b,c in N.items()),F(0))
    defStats[label,len(N),bool(val)]+=1
    if val:
        hit.append((a,W,N,val,label))

P=[];stats=Counter();roots0={}
for a in sorted(L):
    U=vectors(a);V=[prune(R) for R in U]
    for j,R in enumerate(V):
        if R:
            P.append((a,j,R))
            if len(R)<=8:PILOT.setdefault(tuple(sorted(R.items())),("tag",a,j))
        for k in range(j+1,11):
            W=Counter(R);W.subtract(V[k])
            X=tuple(sorted((b,c) for b,c in W.items() if c))
            if 0<len(X)<=8:PILOT.setdefault(X,("difference",a,j,k))
        if R and set(R)<=T:show(a,{j:F(1)},R,"DIRECT PROJECTED")
    X=[(R.copy(),{j:F(1)}) for j,R in enumerate(V) if R]
    def subtract(X,Y,k):
        for b,c in Y.items():
            x=X.get(b,F(0))-k*c
            if x:X[b]=x
            elif b in X:del X[b]
    root=tuple(map(int,"1299968274"))
    while True:
        Z={b for R,W in X for b in R if b not in T}
        if not Z:break
        b=min(Z,key=lambda b:(sum(b in R for R,W in X),b))
        pri=min((len(R),i) for i,(R,W) in enumerate(X) if b in R)[1]
        R,W=X.pop(pri);c=R[b]
        for S,Y in X:
            if b not in S:continue
            k=S[b]/c
            subtract(S,R,k);subtract(Y,W,k)
    left=[(R,W) for R,W in X if R]
    stats[len(left)]+=1
    for R,W in left:
        PILOT.setdefault(tuple(sorted(R.items())),("local",a,tuple(sorted(W.items()))))
        show(a,W,R,"LOCAL EXACT TARGET SUPPORT")
print("MARKED PILOT source count",len(L),"rows",len(P),"union target-only",dict(stats),flush=True)
print("MARKED PILOT support widths",Counter(len(r) for a,j,r in P),"unknown universe",len({b for a,j,R in P for b in R}),flush=True)


print("COMPONENT-COMPATIBLE SOURCE ROWS",len(hit),"outcomes",sorted(defStats.items()),flush=True)
if hit:
 h=min(hit,key=lambda x:(len(x[2]),len(x[1]),x[0],sorted(x[1].items())))
 a,W,N,val,tag=h
 lower=sum((ratio(a,j)*c for j,c in W.items()),F(0))
 print("ACTUAL COMPONENT SEED",a,sorted(W.items()),sorted(N.items()),"ratio",val,"lower RHS",lower,flush=True)
 Z=Counter()
 for b,z in N.items():
    while b!=root:
       c,t,r,u,v=PRE[b]
       Z[t]+=z/v;z*= -F(u,v);b=c
 print("ORIGINAL POSITION DEDUCTION",[(t,c) for t,c in sorted(Z.items()) if c],flush=True)
 V=Counter()
 for j,w in W.items():
    for y,c in vectors(a)[j].items():V[y]+=w*c
 for t,z in Z.items():
    if not z:continue
    b,v,j=t;dd,p=rel(b,19,v,j)
    V[b]-=z*dd
    for y,c in p:V[y]-=z*c
 assert prune(V)=={root:val}
 # If multiple marked rows compete, this one is a cold-independent logical witness irrespective of closure.
 C={"lower":"".join(map(str,a)),"lower_multiplier":str(lower/val),
    "root":"".join(map(str,root)),"target_coefficient":str(val),
    "tags":[(j,str(c)) for j,c in sorted(W.items())],"position_subtract":[("".join(map(str,b)),v,j,str(w)) for (b,v,j),w in sorted(Z.items()) if w]}
 print("EXACT COMPONENT JSON",C,flush=True)
 print("EXACT COMPONENT RHS",[(y,c/val) for y,c in sorted(V.items()) if c and y!=root],flush=True)
Z=close(ROWS|PILOT,K,6)
if hit:
 Z=close(ROWS|PILOT,Z|T,6)
A=Z-K
body=''.join(''.join(map(str,a))+'\n' for a in sorted(A))
print("MARKED NEW TOTAL",len(A),"component",len(A&T),"MIN2",len(A&F2),"MIN3",len(A&F3),sha256(body.encode()).hexdigest(),flush=True)
print("MARKED NEW LABELS"," ".join(body.split()),flush=True)


# Sparse exact paired component border after all seven independent fresh memberships.
from math import gcd,lcm
import heapq
colsKeep=set()
root=tuple(map(int,"1299968274"))
Zknown=Z
def projected(R):
    X=Counter()
    for a,c in R:
        if a in Zknown:continue
        b=root if a in RAT else a;X[b]+=c*RAT.get(a,F(1))
    return {b:u for b,u in X.items() if u}
def irow(D):
    if not D:return ()
    k=lcm(*(u.denominator for u in D.values()))
    R=sorted((a,int(k*c)) for a,c in D.items())
    g=gcd(*(v for a,v in R));g*=1 if R[0][1]>0 else -1
    return tuple((a,v//g) for a,v in R)
# Recover original tagged witnesses for the seven additions separately from the rank experiment.
def marked_basis(z):
    kind,a,j,*k=z
    if kind=="tag":D={j:F(1)}
    elif kind=="difference":D={j:F(1),k[0]:F(-1)}
    elif kind=="local":D=dict(j)
    else:raise ValueError(z)
    return a,D
def proof_inputs(z):
    if isinstance(z[0],str):
        a,D=marked_basis(z)
        R=Counter()
        Y=vectors(a)
        for j,w in D.items():
            for b,c in Y[j].items():R[b]+=w*c
        return R,{a:sum((w*ratio(a,j) for j,w in D.items()),F(0))}
    a,v,j=z;D,R=rel(a,19,v,j)
    C=Counter(dict(R));C[a]+=D
    return C,{}
ALL=ROWS|PILOT;one={};edges=defaultdict(list)
for r,t in sorted(ALL.items()):
    ZZ=[(a,c) for a,c in r if a not in K]
    if len(ZZ)==1:
        a,c=ZZ[0];one.setdefault(a,(t,c))
    if len(ZZ)==2:
        (a,c),(b,e)=ZZ
        edges[a].append((b,F(c),F(e),t));edges[b].append((a,F(e),F(c),t))
proof={}
for a,(t,c) in one.items():proof[a]={t:F(1,c)}
FIF=deque(sorted(one))
while FIF:
    a=FIF.popleft()
    for b,c,e,t in edges[a]:
        if b in proof:continue
        w={t:F(1,e)}
        for k,z in proof[a].items():w[k]=w.get(k,F(0))-z*c/e
        proof[b]={k:z for k,z in w.items() if z}
        FIF.append(b)
for a in sorted(Z-K):
    R=Counter();l=Counter()
    w=proof[a]
    for T0,x in w.items():
        r,L0=proof_inputs(T0)
        for b,z in r.items():R[b]+=x*z
        for b,z in L0.items():l[b]+=x*z
    assert prune(R)=={a:F(1)}
    print("SEVEN CERTIFICATE",a,"row recipe",list(w.items()),"lower",sorted((b,z) for b,z in l.items() if z),
          "known-positive",sum(bool(z) and b!=a and min(d(b,19))>0 for b,z in R.items()),
          "direct",sum(bool(z) and min(d(b,19))<=0 for b,z in R.items()),flush=True)

def run_root(sources,capC,capR,capfill):
    Q={}
    for a in sorted(sources):
        for j,R in enumerate(vectors(a)):
            R=irow(projected(tuple((y,c) for y,c in R.items() if min(d(y,19))>0)))
            if R:Q.setdefault(R,(a,j))
    H={b for r in Q for b,c in r};assert root in H
    print("RANK initial",len(sources),len(Q),len(H),flush=True)
    if len(H)>capC:return None
    for r,tag in sorted(ROWS.items()):
        W=projected(r)
        if W and set(W)<=H:Q.setdefault(irow(W),tag)
    print("RANK assembled",len(Q),len(H),flush=True)
    if len(Q)>capR:return None
    R=[dict(r) for r in sorted(Q)];I={a:set() for a in H}
    for i,r in enumerate(R):
        for a in r:I[a].add(i)
    HP=[(len(v),a) for a,v in I.items() if v and a!=root];heapq.heapify(HP);ranks=0
    while HP:
        s,a=heapq.heappop(HP)
        if not I[a] or len(I[a])!=s:continue
        p=min(I[a],key=lambda i:(len(R[i]),i));w=R[p][a];targets=sorted(I[a]-{p});changes=set(R[p])
        for b in R[p]:I[b].remove(p)
        for i in targets:
            rr=R[i];c=rr[a];g=gcd(c,w)
            v={k:z*(w//g) for k,z in rr.items()}
            for k,z in R[p].items():v[k]=v.get(k,0)-z*(c//g)
            v={k:z for k,z in v.items() if z}
            assert a not in v
            if v:
                g=gcd(*v.values())
                if g!=1:v={k:z//g for k,z in v.items()}
            for k in rr.keys()-v.keys():I[k].remove(i);changes.add(k)
            for k in v.keys()-rr.keys():I[k].add(i);changes.add(k)
            R[i]=v
        R[p]={};ranks+=1
        for b in changes:
            if I[b] and b!=root:heapq.heappush(HP,(len(I[b]),b))
        if ranks%200==0:
            fill=sum(map(len,R))
            print("RANK progress",len(sources),ranks,fill,flush=True)
            if fill>capfill:return None
    live=[r for r in R if r]
    assert all(set(r)<={root} for r in live)
    print("RANK RESULT",len(sources),len(Q),len(H),ranks,len(live),flush=True)
    return bool(live)
run_root({a for a,X in L.items() if root in X},800,5000,300000)
