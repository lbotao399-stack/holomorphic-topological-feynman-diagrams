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

# Exact prioritization of one missing lower seed from the currently reduced two-support graph.
E=defaultdict(set)
for r in ROWS:
    Z=[a for a,c in r if a not in K]
    if len(Z)==2:
        a,b=Z;E[a].add(b);E[b].add(a)
O=[];seen=set()
for a in sorted(E):
    if a in seen:continue
    V={a};W=[a]
    for b in W:
        for c in sorted(E[b]-V):V.add(c);W.append(c)
    seen.update(V)
    low=tuple(sorted(b for b in V if min(d(b,19))==1))
    if low and (V&F2 or V&F3):
        O.append((-(len(V&F2)+len(V&F3)),-len(V),low[0],len(V&F2),len(V&F3),low))
O.sort()
print("UNLOCKABLE COMPONENTS",len(O),flush=True)
for z in O[:12]:print("UNLOCK PRIORITY",z,flush=True)

if len(K-seeds)<50 and O:
    from k5_q7 import COTREES
    priority=tuple(z[2] for z in O[:4]); lo=set()
    for x in priority:
        for C in COTREES:
            a=tuple(z-(i in C) for i,z in enumerate(x))
            if converges(a,17):lo.add(orbit(a))
    assert len(lo)<=500
    zrows={}
    print("TARGETED Q17 SOURCES",len(lo),"targets",priority,flush=True)
    for a in sorted(lo):
        U=[Counter() for _ in range(11)]
        for C in COTREES:
            b=tuple(x+(i in C) for i,x in enumerate(a))
            assert converges(b,19)
            if min(d(b,19))<=0:continue
            y=orbit(b)
            if y in K:continue
            U[10][y]+=1
            for j in C:U[j][y]+=1
        for j,Q0 in enumerate(U):
            w=tuple((a,c) for a,c in sorted(Q0.items()) if c)
            if 0<len(w)<=3:zrows.setdefault(w,("q17-tag",a,j))
            for k in range(j+1,11):
                Q1=Q0.copy();Q1.subtract(U[k])
                w=tuple((a,c) for a,c in sorted(Q1.items()) if c)
                if 0<len(w)<=3:zrows.setdefault(w,("q17-difference",a,j,k))
    print("TARGETED Q17 ROWS",len(zrows),Counter(map(len,zrows)),flush=True)
    L=close(ROWS|zrows,K,5)
    print("TARGETED Q17 NEW",len(L-K),"min2/min3",len((L-K)&F2),len((L-K)&F3),flush=True)

