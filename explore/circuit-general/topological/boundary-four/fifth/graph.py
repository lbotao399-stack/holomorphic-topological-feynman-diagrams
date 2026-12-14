from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from angular import connected,det,edges,orbit,representatives,sign
from collections import Counter
from itertools import combinations,product
from math import prod
from prepare import candidates,encode


def bridge(g):
    n=len(g)
    E=[(i,j if j>=0 else n) for i,j in edges(g)]
    for k in range(2*n):
        v={n}
        for _ in range(n):
            for i,j in E[:k]+E[k+1:]:
                if i in v or j in v:v.update((i,j))
        if len(v)<n+1:return True
    return False


def splitcones(g):
    """Add a positive link from 0 to 1 to restrict to b >= 0."""
    n=len(g)
    E=edges(g)
    B=[[int(i==u)-int(i==v) for i in range(n)] for u,v in E]
    T=next(t for t in combinations(range(2*n),n) if det([B[i] for i in t]))
    W=[i for i in range(2*n) if i not in T]
    ext=2*n
    und=tuple((a,b if b>=0 else n+2+b) for a,b in E)+((n,n+1),)
    def rank(face):
        ed=set().union(*face)
        used=[set([j]) for j in range(n+2)]
        for i in ed:
            u,v=und[i]
            both=used[u]|used[v]
            for j in both:
                used[j]=both
        return len(ed)-n-2+len(set(min(u) for u in used))
    def fan(rays,d):
        if len(rays)==d:
            yield rays
        else:
            v=rays[0]
            found=set()
            for i in v:
                face=tuple(c for c in rays if i not in c)
                if face in found or rank(face)!=d-1:continue
                found.add(face)
                for piece in fan(face,d-1):yield (v,)+piece
    for orient in product((1,-1),repeat=2*n):
        adj=[[] for _ in range(n+2)]
        for e,(a,b) in enumerate(und):
            if e!=ext and orient[e]<0:a,b=b,a
            adj[a].append((b,e))
        if not all(adj):continue
        cycles=[]
        def walk(start,a,used,route):
            for b,e in adj[a]:
                if b==start:
                    cycles.append(tuple(sorted(route+(e,))))
                elif b>start and b not in used:
                    walk(start,b,used+[b],route+(e,))
        for start in range(n+2):walk(start,start,[start],())
        if rank(cycles)<n:continue
        assert len(set().union(*cycles))==2*n+1
        BT=det([B[e] for e in T])*prod(orient[e] for e in T)*sign(list(T)+W)
        for simplex in fan(tuple(sorted(cycles)),n):
            m=det([[int(e in c) for e in W] for c in simplex])
            assert m
            b=tuple(-sum(orient[e] for e in c if e!=ext and E[e][1]==-1) for c in simplex)
            assert b==tuple(int(ext in c) for c in simplex)
            yield 2*BT*prod(orient)*(1 if m>0 else -1),tuple(sum(1<<e for e in c if e!=ext) for c in simplex)


def queries(g):
    if bridge(g):return {}
    table=Counter()
    for s,cycles in splitcones(g):
        table[tuple(sorted(cycles))]+=sign(cycles)*s
    return {c:w for c,w in table.items() if w}


def serialize(g,f):
    data=queries(g)
    print(encode(g),len(data),file=f)
    for c,w in data.items():print(w,*c,file=f)
