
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

import sys
from pathlib import Path
from base64 import b64decode
from zlib import decompress
from fractions import Fraction as F
from collections import deque
from math import gcd,lcm
from k5_q7 import COTREES
def readseed(path):
    p=Path(path).read_bytes().strip()
    if b"\n" not in p:p=decompress(b64decode(p))
    return p.rstrip()+b"\n"
p=readseed(sys.argv[1]);q=Path(sys.argv[2]).read_bytes().rstrip()+b"\n";z=Path(sys.argv[3]).read_bytes().rstrip()+b"\n"
assert [sha256(h).hexdigest() for h in (p,q,z)]==[
"251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45",
"9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702",
"e002a6315f010efd72b78fde7d67abc94e888be2217186a7325dc9191d17be09"]
K={tuple(map(int,t)) for t in (p+q+z).decode().split()}
assert len(K)==31721
ROWS=ROWS_NON2|ROWS_NON3
RAT0={tuple(map(int,k)):F(x,y) for k,x,y in [["1299968274",1,1],["1389958365",-1,13],["1389968364",1,13],["1389978363",-1,13],["2279937648",1,1],["2279937738",-1,1],["2279946558",1,1],["2279946648",-1,1],["2279946738",1,1],["2279946828",-1,1],["2279955558",-1,1],["2279955648",1,1],["2279955738",-1,1],["2279955828",1,1],["2279964648",-1,1],["2279964738",1,1],["2388678393",1,13],["2388948366",-1,13],["2388958365",1,13],["2388968364",-1,13],["2388978363",1,13],["3369837648",1,13],["3369837738",-1,13],["3369846558",1,13],["3369846648",-1,13],["3369846738",1,13],["3369855558",-1,13],["3369855648",1,13],["3369855738",-1,13],["3369864648",-1,13],["3369864738",1,13],["3369873738",-1,13]]}
target=tuple(map(int,"1299968274"))
def unfold(R,U,K):
    W=defaultdict(list)
    for r,t in sorted(R.items()):
        V=[(a,c) for a,c in r if a not in K]
        if len(V)==2:
            (a,c),(b,e)=V
            W[a].append((b,-F(c,e),t,c,e));W[b].append((a,-F(e,c),t,e,c))
    piv={U:F(1)};rank=deque([U]);pre={}
    while rank:
        a=rank.popleft()
        for b,z,t,c,e in W[a]:
            y=piv[a]*z
            if b in piv:assert piv[b]==y
            else:piv[b]=y;rank.append(b);pre[b]=(a,t,c,e)
    return piv,pre
RAT,PRE=unfold(ROWS,target,K)
assert all(RAT[b]==r for b,r in RAT0.items())
print("BASE COMPONENT",len(RAT0),len(RAT),flush=True)
def lowparents(X):
    Y=set()
    for t in X:
        for C in COTREES:
            a=tuple(w-(i in C) for i,w in enumerate(t))
            if converges(a,17):Y.add(orbit(a))
    return Y
S=lowparents(RAT0);T=lowparents(t for t in RAT0 if min(d(t,19))==1)
assert len(S)==773 and len(T)==222
def vec(a):
    V=[Counter() for _ in range(11)]
    for C in COTREES:
        b=tuple(w+(i in C) for i,w in enumerate(a))
        assert converges(b,19)
        if min(d(b,19))<=0:continue
        y=orbit(b);V[10][y]+=1
        for i in C:V[i][y]+=1
    return V
def proper(R,K0):
    return tuple((a,c) for a,c in sorted(R.items()) if c and a not in K0)
M={};P={}
for a in sorted(S):
    V=vec(a)
    for j,r in enumerate(V):
        X=proper(r,K)
        if X:
            M.setdefault(X,("mark",a,j))
            P.setdefault(X,("mark",a,j))
        for l in range(j+1,11):
            W=r.copy();W.subtract(V[l]);X=proper(W,K)
            if 0<len(X)<=12:P.setdefault(X,("difference",a,j,l))
print("CROSS FULL RAW",len(M),"incl diff",len(P),flush=True)
def close(A,K0,cap):
    K1=set(K0);ss={}
    for wave in range(cap):
        one={};G=defaultdict(list)
        for r,t in sorted(A.items()):
            q=[(a,c) for a,c in r if a not in K1]
            if len(q)==1:one.setdefault(q[0][0],(t,F(1,q[0][1])))
            if len(q)==2:
                (a,c),(b,e)=q;G[a].append((b,-F(c,e),t,c,e));G[b].append((a,-F(e,c),t,e,c))
        known=set(one);seen=set();C=0
        for a in sorted(G):
            if a in seen:continue
            Q={a:F(1)};todo=[a];bad=False
            for b in todo:
                for y,f,t,c,e in G[b]:
                    z=Q[b]*f
                    if y in Q:
                        if Q[y]!=z:bad=True
                    else:Q[y]=z;todo.append(y)
            seen.update(Q)
            if bad or any(x in one for x in Q):
                known.update(Q);C+=int(bad)
        new=known-K1
        print("CROSS WAVE",wave,len(new),"component",len(new&RAT.keys()),"single",len(one),"bad",C,flush=True)
        for a,e in sorted(one.items()):
            if a in new:ss.setdefault(a,e)
        K1.update(new)
        if not new:break
    return K1,ss
K1,single=close(ROWS|P,K,6)
delta=K1-K
body=''.join(''.join(map(str,a))+'\n' for a in sorted(delta))
print("CROSS TOTAL",len(delta),"component",len(delta&RAT.keys()),sha256(body.encode()).hexdigest(),flush=True)
print("CROSS LABELS"," ".join(body.split()),flush=True)
for a,(t,w) in sorted(single.items()):
    if isinstance(t[0],str):print("CROSS RAW SINGLE",a,t,w,flush=True)


# Reconstruct exact original-row recipes for the 20 additions.
from collections import deque
A=ROWS|P;known=set(K);proof={}
for wave in range(6):
    one={};edges=defaultdict(list)
    for row,t in sorted(A.items()):
        w=[(a,c) for a,c in row if a not in known]
        if len(w)==1:
            a,c=w[0];one.setdefault(a,(t,row,c))
        if len(w)==2:
            (a,c),(b,e)=w;edges[a].append((b,t,row,c,e));edges[b].append((a,t,row,e,c))
    produced={}
    def addscaled(dst,src,k):
        for o,v in src.items():
            z=dst.get(o,F(0))+k*v
            if z:dst[o]=z
            elif o in dst:del dst[o]
    def clean(t,row,k):
        U={t:k}
        for b,z in row:
            if b in proof:addscaled(U,proof[b],-k*z)
        return U
    for a,(t,row,c) in sorted(one.items()):produced[a]=clean(t,row,F(1,c))
    Q=deque(produced)
    while Q:
        a=Q.popleft()
        for b,t,row,c,e in edges[a]:
            if b in produced:continue
            W=clean(t,row,F(1,e));addscaled(W,produced[a],-F(c,e));produced[b]=W;Q.append(b)
    if not produced:break
    assert set(produced)<=delta
    proof.update(produced);known.update(produced)
assert set(proof)==delta
orows={}
for r,t in A.items():orows[t]=r
# Verify each certificate in the projected original arithmetic; unprojected identities
# and RHS can be separately reconstructed from these mark and position source labels.
W={}
for a,Z in sorted(proof.items()):
    acc=Counter()
    for t,x in Z.items():
        for b,c in orows[t]:acc[b]+=x*c
    assert {b:c for b,c in acc.items() if c and b not in K}=={a:F(1)}
    ls=Counter()
    for t,x in Z.items():
        if not isinstance(t[0],str):continue
        kind,b,j,*ls2=t
        f=lambda j:F(1) if j==10 else F(2*b[j],17)
        c=f(j) if kind=="mark" else f(j)-f(ls2[0])
        ls[b]+=x*c
    W[a]=(Z,ls)
    print("CROSS EXACT CERT",a,[(t,str(x)) for t,x in sorted(Z.items(),key=lambda k:repr(k[0])) if x],
          "lower",[(b,str(x)) for b,x in sorted(ls.items()) if x],flush=True)


# Exact cross-source search. First restrict the predecessors to all 13 minimum-one
# alternates (222 sources), then project their support, including the 32 signed positions.
from resource import getrusage,RUSAGE_SELF
import heapq
from time import monotonic
start=monotonic()
def collapsed(r):
    X=Counter()
    for a,c in r:
        if a in K1:continue
        b=target if a in RAT else a;X[b]+=c*RAT.get(a,F(1))
    return {a:c for a,c in X.items() if c}
def norm(X):
    if not X:return (),F(1)
    D=lcm(*(u.denominator for u in X.values()))
    L=sorted((a,int(D*c)) for a,c in X.items())
    g=gcd(*(c for a,c in L))
    if L[0][1]<0:g=-g
    return tuple((a,c//g) for a,c in L),F(D,g)
C={}
for a in sorted(T):
    for j,R in enumerate(vec(a)):
        W=proper(R,K)
        r,f=norm(collapsed(W))
        if r:C.setdefault(r,(("mark",a,j),f))
H={a for q in C for a,c in q}
print("CROSS-RANK INITIAL",len(T),len(C),len(H),flush=True)
assert len(H)<=4200 and (target in H or target in K1)
for r,t in sorted(ROWS.items()):
    q,f=norm(collapsed(r))
    if q and all(a in H for a,c in q):C.setdefault(q,(t,f))
print("CROSS-RANK FINAL",len(C),len(H),flush=True)
assert len(C)<=7200
sha=sha256(''.join(repr((r,t))+'\n' for r,t in sorted(C.items())).encode()).hexdigest()
print("CROSS-RANK MATRIX SHA",sha,flush=True)
entries=sorted(C.items());R=[dict(r) for r,data in entries];I={a:set() for a in H}
for i,r in enumerate(R):
 for a in r:I[a].add(i)
node=list(range(len(R)));dag=[]
HP=[(len(v),a) for a,v in I.items() if v and a!=target];heapq.heapify(HP);ranks=0
while HP:
 s,a=heapq.heappop(HP)
 if not I[a] or len(I[a])!=s:continue
 p=min(I[a],key=lambda i:(len(R[i]),i));w=R[p][a];ts=sorted(I[a]-{p});changes=set(R[p])
 for b in R[p]:I[b].remove(p)
 for i in ts:
    rr=R[i];c=rr[a];gc=gcd(c,w)
    eta=w//gc;xi=-c//gc
    v={k:z*eta for k,z in rr.items()}
    for k,z in R[p].items():v[k]=v.get(k,0)+z*xi
    v={k:z for k,z in v.items() if z}
    assert a not in v
    if v:
        g=gcd(*v.values())
        if g!=1:v={k:z//g for k,z in v.items()}
        dag.append((node[i],node[p],F(eta,g),F(xi,g)))
        node[i]=len(entries)+len(dag)-1
    for k in rr.keys()-v.keys():I[k].remove(i);changes.add(k)
    for k in v.keys()-rr.keys():I[k].add(i);changes.add(k)
    R[i]=v
 R[p]={};ranks+=1
 for b in changes:
    if I[b] and b!=target:heapq.heappush(HP,(len(I[b]),b))
 if ranks%100==0:
    fill=sum(map(len,R));rss=getrusage(RUSAGE_SELF).ru_maxrss
    largest=max((v.bit_length() for t in R for v in t.values()),default=0)
    if ranks%250==0:print("CROSS-RANK PROGRESS",ranks,fill,rss,len(dag),largest,flush=True)
    if fill>650000 or rss>1000000 or len(dag)>1600000 or largest>8192:
       print("CROSS-RANK RESOURCE STOP",ranks,fill,rss,len(dag),largest,flush=True)
       raise SystemExit(0)
live=[(i,r) for i,r in enumerate(R) if r]
assert all(set(r)<={target} for i,r in live)
print("CROSS-RANK RESULT",ranks,len(live),"elapsed",monotonic()-start,flush=True)
if live:
 i,r=live[0];Z=defaultdict(F);Z[node[i]]=F(1,r[target]);P=defaultdict(F)
 while Z:
    k=max(Z);x=Z.pop(k)
    if not x:continue
    if k<len(entries):P[k]+=x
    else:
        a,b,u,v=dag[k-len(entries)];Z[a]+=x*u;Z[b]+=x*v
 check=Counter()
 for k,x in P.items():
    r,(t,fac)=entries[k]
    for a,c in r:check[a]+=x*c
 assert {a:c for a,c in check.items() if c}=={target:F(1)}
 print("CROSS-RANK WITNESS",[(entries[k][1][0],str(x*entries[k][1][1])) for k,x in sorted(P.items()) if x],flush=True)
