#!/usr/bin/env python3
"""Strict-position exact membership propagation, bounded to three waves by default."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from hashlib import sha256
from math import gcd
from k5_q15_geometry import orbit,converges,INC,POS
n=19;m=9
def deficits(a,n):return tuple(sum(a[e] for e in g)-n for g in INC)
def make_move(a,r,u):
    b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
def nrm(r):
    A=sorted((i,c) for i,c in r.items() if c)
    if not A:return ()
    g=gcd(*(v for i,v in A));g*=1 if A[0][1]>0 else -1
    return tuple((i,c//g) for i,c in A)
import sys
if len(sys.argv)>1:
    data=Path(sys.argv[1]).read_bytes()
else:
    data=Path(__file__).with_name("k5-q19-pocket-477-labels.txt").read_bytes()
assert sha256(data).hexdigest()=="596f14997449cbd3cee8cbd86a25e16d8ab33635eb3c1ebd64204e0991fb1d62"
U=[tuple(map(int,a)) for a in data.decode().split()]
assert len(U)==477 and all(orbit(a)==a and converges(a,n) for a in U)
from itertools import combinations
ED=tuple(combinations(range(5),2)); EID={e:i for i,e in enumerate(ED)}
TR=tuple(combinations(range(5),3)); TRID={e:i for i,e in enumerate(TR)}
TES=tuple(tuple(EID[e] for e in combinations(t,2)) for t in TR)
core={}
for j in range(5):
    for v in range(5):
        if v==j:continue
        K=[i for i in range(5) if i not in (j,v)]
        core[j,v]=tuple(TRID[tuple(sorted((v,*t)))] for t in combinations(K,2)),tuple(EID[tuple(sorted((v,k)))] for k in K),tuple(K)
def quick(a,d,j,v,m,ts):
    tt,ee,K=core[j,v]
    return d[j]<m and all(a[e]<m for e in INC[j]) and all(a[e]>=2 for e in ee) and all(ts[t]>=m+2 for t in tt)


from fractions import Fraction as F
def fullrow(a,d,v,j):
    e=POS[tuple(sorted((v,j)))];R=Counter()
    if min(d)>0:
        R[a]=-3*n+4*a[e]+2*sum(a[POS[tuple(sorted((v,k)))]] for k in range(5) if k not in (v,j))
    for k in range(5):
        if k in (v,j):continue
        r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
        for u,sgn in ((e,-1),(t,1)):
            b=make_move(a,r,u);assert converges(b,n)
            if min(deficits(b,n))>0:R[orbit(b)]+=sgn*(n-2*a[u]-2)
    return nrm(R)
moves=sorted({(EID[tuple(sorted((v,k)))],EID[tuple(sorted((j,i)))]) for v in range(5) for j in range(5) if j!=v for k in range(5) if k not in (v,j) for i in (v,k)})
layer=set(U);known=set(U);seen=set();allrows={}
for wave in range(4 if '--four' in sys.argv else 3):
    pool=set(layer)
    for a in sorted(layer):
        for r,u in moves:
            if a[u]<2 or a[r]==m:continue
            b=make_move(a,u,r)
            if converges(b,n):pool.add(orbit(b))
    for a in sorted(pool-seen):
        d=deficits(a,n);ts=tuple(sum(a[e] for e in t) for t in TES)
        for j in range(5):
            for v in range(5):
                if v==j or not quick(a,d,j,v,m,ts):continue
                r=fullrow(a,d,v,j)
                if r:allrows.setdefault(r,(a,v,j))
    seen|=pool
    new={};B=defaultdict(list)
    for r,p in sorted(allrows.items()):
        q=tuple((a,c) for a,c in r if a not in known)
        if len(q)==1:new.setdefault(q[0][0],("single",p,r))
        if len(q)==2:
            (a,c),(b,d)=q;B[a].append((b,-F(c,d),r,p));B[b].append((a,-F(d,c),r,p))
    seen2=set()
    for a in sorted(B):
        if a in seen2:continue
        rat={a:F(1)};queue=[a];bad=False
        for x in queue:
            for y,c,r,p in B[x]:
                z=rat[x]*c
                if y in rat:
                    if rat[y]!=z:bad=True
                else:rat[y]=z;queue.append(y)
        seen2.update(rat)
        if bad or any(x in new for x in rat):
            for x in rat:new.setdefault(x,("two",a,len(rat),bad))
    layer=set(new)-known
    body='\n'.join(''.join(map(str,a)) for a in sorted(layer))+'\n'
    print("WAVE_SHA256",wave,sha256(body.encode()).hexdigest(),flush=True)
    print("WAVE",wave,"source",len(pool),"rows",len(allrows),"new",len(layer),"outside",sum(deficits(x,n).count(1)!=3 for x in layer),"profiles",Counter(tuple(sorted(deficits(a,n))) for a in layer),flush=True)
    for a in sorted(layer):
        if deficits(a,n).count(1)!=3 and new[a][0]=="single":
            print("NEW EXAMPLE",a,new[a],flush=True);break
    known|=layer
    if not layer:break
