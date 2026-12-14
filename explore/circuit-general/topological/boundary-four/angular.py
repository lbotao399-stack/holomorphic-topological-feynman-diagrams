"""Ordered-height Fourier transform of the harmonic half-plane propagator."""
from collections import Counter
from functools import cache
from itertools import product, permutations, combinations
from math import prod


def sign(x):
    return (-1)**sum(x[i]>x[j] for i in range(len(x)) for j in range(i+1,len(x)))


def orbit(g):
    n=len(g)
    for p in permutations(range(n)):
        for mirror in (0,1):
            perm = (mirror,1-mirror)+tuple(2+i for i in p)
            h=[None]*n
            s=(-1)**(mirror*n)
            for i,(u,v) in enumerate(g):
                a,b=perm[u],perm[v]
                if a>b:
                    s=-s
                    a,b=b,a
                h[p[i]]=a,b
            yield tuple(h),s


def representatives(n):
    seen=set()
    for g in product(*(list(combinations([j for j in range(2+n) if j!=i],2))
                       for i in range(2,2+n))):
        if g in seen:
            continue
        data=list(orbit(g))
        seen.update(x for x,s in data)
        yield g,len(set(x for x,s in data)),sum(s for x,s in data if x==g)


def edges(g):
    return [(i-2,k-2) for i,pair in enumerate(g,2) for k in pair]


def connected(g):
    m={0}
    for _ in range(len(g)):
        for i,j in edges(g):
            if j>=0 and (i in m or j in m):
                m.update([i,j])
    return len(m)==len(g)


def det(a):
    if len(a)==1:return a[0][0]
    if len(a)==2:return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    if len(a)==3:
        x,y,z=a
        return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
    b=[list(r) for r in a]
    d=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if b[j][i]),None)
        if j is None:return 0
        if j!=i:
            b[j],b[i]=b[i],[-q for q in b[j]]
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                b[j][k]=(b[j][k]*b[i][i]-b[j][i]*b[i][k])//d
        d=b[i][i]
    return d


def cones(g):
    n=len(g)
    E=edges(g)
    B=[[int(i==u)-int(i==v) for i in range(n)] for u,v in E]
    T=next((t for t in combinations(range(2*n),n) if det([B[i] for i in t])),None)
    if T is None:return
    W=[i for i in range(2*n) if i not in T]
    und=tuple((a,b if b>=0 else n) for a,b in E)
    def rank(face):
        ed=set().union(*face)
        used=[set([j]) for j in range(n+1)]
        for i in ed:
            u,v=und[i]
            both=used[u]|used[v]
            for j in both:
                used[j]=both
        return len(ed)-n-1+len(set(min(u) for u in used))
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
                for piece in fan(face,d-1):
                    yield (v,)+piece
    for orient in product((1,-1),repeat=2*n):
        adj=[[] for _ in range(n+1)]
        for e,(a,b) in enumerate(und):
            if orient[e]<0:a,b=b,a
            adj[a].append((b,e))
        if not all(adj):continue
        cycles=[]
        def walk(start,a,used,route):
            for b,e in adj[a]:
                if b==start:
                    cycles.append(tuple(sorted(route+(e,))))
                elif b>start and b not in used:
                    walk(start,b,used+[b],route+(e,))
        for start in range(n+1):
            walk(start,start,[start],())
        if rank(cycles)<n:continue
        assert len(set().union(*cycles))==2*n
        BT=det([B[e] for e in T])*prod(orient[e] for e in T)*sign(list(T)+W)
        # A common ray order makes opposite orientations use identical fans.
        for simplex in fan(tuple(sorted(cycles)),n):
            m=det([[int(e in c) for e in W] for c in simplex])
            assert m
            b=tuple(-sum(orient[e] for e in c if E[e][1]==-1) for c in simplex)
            assert any(b) and max(map(abs,b))==1
            yield BT*prod(orient)*(1 if m>0 else -1),simplex,b


def kernels(g):
    n=len(g)
    EE=edges(g)
    store=Counter()
    sectors=list(cones(g))
    for order in permutations(range(n)):
        jump=[order.index(i) for i in range(n)]
        for sig in product((1,-1),repeat=sum(y>=0 for x,y in EE)):
            seq=iter(sig)
            rows=[]
            chi=sign(order)
            for u,v in EE:
                x,y=jump[u],jump[v] if v>=0 else n
                t=next(seq) if v>=0 else 1
                if x>y:
                    x,y=y,x
                    chi*=t
                rows.append(tuple((j>=x)+t*(j>=y) for j in range(n)))
            @cache
            def row(c):
                vals=tuple(map(sum,zip(*(rows[e] for e in c))))
                assert all(x%2==0 for x in vals)
                return tuple(x//2 for x in vals)
            for eps,simplex,b in sectors:
                mat=tuple(row(c) for c in simplex)
                d=det(mat)
                if d:
                    factors=tuple(sorted(x+(y,) for x,y in zip(mat,b)))
                    store[factors]+=d*eps*chi
    for factors, c in store.items():
        conjugate=tuple(sorted(r[:-1]+(-r[-1],) for r in factors))
        assert store[conjugate]==(-1)**n*c
    return {k:v for k,v in store.items() if v}
