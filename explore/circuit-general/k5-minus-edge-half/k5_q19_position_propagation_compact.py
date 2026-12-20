#!/usr/bin/env python3
"""Strict-position exact membership propagation, with five exact waves."""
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
import argparse
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("seeds", nargs="?", type=Path, default=Path(__file__).with_name("k5-q19-pocket-477-labels.txt"))
parser.add_argument("--emit-known", type=Path, help="write exact sorted canonical membership labels")
args = parser.parse_args()
data = args.seeds.read_bytes()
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

from resource import getrusage,RUSAGE_SELF
from functools import lru_cache
@lru_cache(maxsize=200000)
def pack(a):
    i=0
    for x in a:i=10*i+x
    return i
def un(i):return tuple(map(int,str(i)))
layer=set(U);known={pack(a) for a in layer};seen=set();allrows=set()
for wave in range(5):
    pool=set(layer)
    for a in sorted(layer):
        for r,u in moves:
            if a[u]<2 or a[r]==m:continue
            b=make_move(a,u,r)
            if converges(b,n):pool.add(orbit(b))
    print('START',wave,len(pool),len(seen),len(allrows),'maxrssKiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
    assert len(pool)<=170000
    for ai,a in enumerate(sorted(pool-seen)):
        d=deficits(a,n);ts=tuple(sum(a[e] for e in t) for t in TES)
        for j in range(5):
            for v in range(5):
                if v==j or not quick(a,d,j,v,m,ts):continue
                r=fullrow(a,d,v,j)
                if r:
                    rr=tuple(pack(b)*128+c+64 for b,c in r);assert all(-64<c<64 for b,c in r)
                    allrows.add(rr)
        if ai%2000==0:
            assert len(allrows)<1550000
            assert getrusage(RUSAGE_SELF).ru_maxrss<1200000
    seen|=pool
    new=set();B=defaultdict(list)
    for r in allrows:
        q=[(k//128,k%128-64) for k in r if k//128 not in known]
        if len(q)==1:new.add(q[0][0])
        if len(q)==2:
            (a,c),(b,d)=q;B[a].append((b,-F(c,d)));B[b].append((a,-F(d,c)))
    seen2=set();cycle=0;anchor=0
    for a in sorted(B):
        if a in seen2:continue
        rat={a:F(1)};queue=[a];bad=False
        for x in queue:
            for y,c in B[x]:
                z=rat[x]*c
                if y in rat:
                    if rat[y]!=z:bad=True
                else:rat[y]=z;queue.append(y)
        seen2.update(rat)
        if bad:
            new.update(rat);cycle+=1
        elif any(x in new for x in rat):
            new.update(rat);anchor+=1
    born=new-known
    layer={un(i) for i in born};known|=born
    dig=sha256(('\n'.join(map(str,sorted(born)))+'\n').encode()).hexdigest()
    prof=Counter(tuple(sorted(deficits(a,n))) for a in layer)
    print('RESULT',wave,len(layer),len(known),len(allrows),cycle,anchor,dig,'maxrssKiB',getrusage(RUSAGE_SELF).ru_maxrss,sorted(prof.items()),flush=True)
    if not layer:break

if args.emit_known is not None:
    labels = "\n".join(map(str, sorted(known)))+"\n"
    assert len(known) == 31220
    assert sha256(labels.encode()).hexdigest() == "251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45"
    args.emit_known.write_bytes(labels.encode())
