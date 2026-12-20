#!/usr/bin/env python3
"""Exact q19 narrow shift+position subsystem; --export for sparse witnesses."""
from k5_q15_geometry import enumeration,orbit,converges,INC,POS

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd
from time import monotonic
from hashlib import sha256
import k5_q7 as base
E=tuple(combinations(range(5),2));START=monotonic()
T=[]
for C in base.COTREES:
    d=tuple(sum(i in E[j] for j in range(10) if j not in C) for i in range(5))
    T.append((C,d))
@lru_cache(None)
def records(ell):
    good=[(C,d) for C,d in T if all(a+2>b for a,b in zip(ell,d))]
    hits=[sum(i in C for C,d in good) for i in range(10)]
    complem=[len(good)-h for h in hits]
    diff=[sum((i in C)!=(j in C) for C,d in good) for i,j in combinations(range(10),2)]
    return good,hits,complem,diff
def nrm(r):
    A=sorted((i,c) for i,c in r.items() if c)
    if not A:return ()
    g=gcd(*(v for i,v in A));g*=1 if A[0][1]>0 else -1
    return tuple((i,c//g) for i,c in A)
def support(n,cap):
    low=sorted(enumeration(n-2));S={};stats=Counter();examples={}
    for a in low:
        d=tuple(sum(a[e] for e in g)-(n-2) for g in INC)
        if min(d)<0:continue
        good,h,c,diff=records(d)
        # Narrow scan permits every combination when source has two zero
        # deficits; otherwise keep only indexed supports no wider than cap.
        wide=(d.count(0)==2)
        keys=[]
        if wide or len(good)<=cap:keys.append((-1,-1))
        keys.extend((j,-1) for j,k in enumerate(h) if (wide or k<=cap))
        keys.extend((-1,j) for j,k in enumerate(c) if k and (wide or k<=cap))
        keys.extend((j,k) for k0,(j,k) in enumerate(combinations(range(10),2)) if diff[k0] and (wide or diff[k0]<=cap))
        if not keys:continue
        stats["source"]+=1
        data=[(C,orbit(tuple(x+(j in C) for j,x in enumerate(a)))) for C,_ in good]
        U=Counter(b for C,b in data);M=[Counter(b for C,b in data if j in C) for j in range(10)]
        for j,k in keys:
            stats["candidate"]+=1
            A=(U if j<0 else M[j]).copy()
            if k>=0:A.subtract(M[k])
            r=nrm(A)
            if 0<len(r)<=5:
                S.setdefault(r,(a,j,k));stats[len(r)]+=1
                examples.setdefault(len(r),(a,j,k,r))
    print("sampled",n,cap,sorted((str(k),v) for k,v in stats.items()),"unique",Counter(map(len,S)),"seconds",round(monotonic()-START,2),flush=True)
    print("examples",examples,flush=True)
    return S
def close(S):
    # Exact rational two-variable elimination plus singleton deletion.
    from fractions import Fraction as F
    Z=set();rounds=[]
    while True:
        Q={i for r in S for i,c in r if i not in Z and sum(j not in Z for j,d in r)==1}
        G=defaultdict(list)
        for r in S:
            b=[(i,c) for i,c in r if i not in Z|Q]
            if len(b)==2:
                (i,c),(j,d)=b;v=-F(c,d);G[i].append((j,v));G[j].append((i,1/v))
        seen=set();bad=set()
        for i in G:
            if i in seen:continue
            P={i:F(1)};todo=[i];consistent=True
            for j in todo:
                for k,v in G[j]:
                    x=P[j]*v
                    if k in P:
                        if x!=P[k]:consistent=False
                    else:P[k]=x;todo.append(k)
            seen.update(P)
            if not consistent:bad.update(P)
        if not (Q or bad):break
        Z|=Q|bad;rounds.append((len(Q),len(bad)))
    print("closure",rounds,len(Z),flush=True)
    print("labels",["".join(map(str,a)) for a in sorted(Z)][:50],flush=True)
    return Z

import sympy as sy
from sympy.polys.domains import ZZ
from sympy.polys.matrices import DomainMatrix
def pivot(r):
    r=[{j:int(c) for j,c in enumerate(v) if c} for v in r]
    m=max((i for a in r for i in a),default=-1)+1
    A=DomainMatrix({i:a for i,a in enumerate(r) if a},(len(r),m),ZZ)
    return A.rank()

def verify(k):
    G=[C for C,d in T if all(x+2>y for x,y in zip(k,d))]
    Z=tuple(i for i,x in enumerate(k) if x==0)
    core=tuple(i for i,j in enumerate(E) if all(w not in Z for w in j))
    M=tuple(tuple(int(j in C) for C in G) for j in range(10))
    U=(1,)*len(G)
    assert all(sum(M[j][k] for j in range(10))==6 for k in range(len(G)))
    for row in G:
        for z in Z:assert sum(z in E[e] for e in row)==3
        if len(Z)==1:assert sum(j in row for j in core)==3
        if len(Z)==2:
            e=E.index(Z)
            assert e in row and sum(j in row for j in core)==1
            for z in Z:assert sum(z in E[j] for j in row if j!=e)==2
    rank=pivot((U,*M));assert rank<=10 if len(Z)==0 else rank<=(9 if len(Z)==1 else 7)
    return len(G),rank

def survey(n):
    D=Counter()
    for a in enumeration(n-2):
        d=tuple(sorted(sum(a[e] for e in grp)-(n-2) for grp in INC))
        if d[0]>=0:D[tuple(min(3,x) for x in d)]+=1
    Q=Counter()
    for k,count in D.items():
        u,r=verify(k)
        Q[k.count(0),r]+=count
    print("incidence ranks weighted by source count",n,len(D),sorted(Q.items()),"tags",sum(r*c for (z,r),c in Q.items()),flush=True)
    V=Counter()
    for d in {d for C,d in T}:
        X=[C for C,e in T if e==d]
        M=tuple(tuple(int(j in C) for C in X) for j in range(10))
        V[tuple(sorted(d)),pivot(((1,)*len(X),*M))]+=1
    print("fixed-degree blocks ranks exact",sorted(V.items()),flush=True)

def component_test(S,cap=120):
    from collections import deque
    G=defaultdict(list);listed=list(S)
    for j,r in enumerate(listed):
        for a,w in r:G[a].append(j)
    seen=set();components=[]
    for a in sorted(G):
        if a in seen:continue
        Q=[a];seen.add(a);rs=set()
        for b in Q:
            for j in G[b]:
                if j in rs:continue
                rs.add(j)
                for c,w in listed[j]:
                    if c not in seen:seen.add(c);Q.append(c)
        components.append((sorted(Q),[listed[j] for j in sorted(rs)]))
    exact=Counter();sol=[];detected=[]
    for X,Y in components:
        if len(X)>cap:continue
        ix={x:j for j,x in enumerate(X)}
        A=DomainMatrix({i:{ix[x]:w for x,w in r} for i,r in enumerate(Y)},
              (len(Y),len(X)),ZZ)
        V,piv=A.rref()
        # Full exact reduced rows; a singleton certifies one membership.
        D=V.rep.to_sdm()
        z=[X[next(iter(r))] for row,r in D.items() if len(r)==1]
        sol.extend(z)
        exact[len(X),len(Y),len(piv),len(z)]+=1
        if z:detected.append((X,Y,z))
    print("components",len(components),"max",max(len(X) for X,Y in components),
        "largest",sorted((len(X),len(Y)) for X,Y in components)[-10:],"exact stats",sorted(exact.items()),
        "certified",len(sol),"seconds",round(monotonic()-START,2),flush=True)
    print("short forced labels",["".join(map(str,a)) for a in sorted(sol)][:50],flush=True)
    if detected:
        X,Y,z=detected[0]
        print("witness first",X,[(r,S[r]) for r in Y],z,flush=True)
    return exact,sol


from itertools import permutations
def add_position(S,n=19):
    active={a for row in S for a,z in row}
    cache={};known={}
    out={};stats=Counter()
    for a in sorted(active):
        cache.clear()
        for v,j in permutations(range(5),2):
            d=POS[tuple(sorted((v,j)))]
            ops=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
                  for k in range(5) if k not in (v,j))
            if a[d]>=n//2 or any(a[r]<=1 or a[t]>=n//2 for r,t in ops):continue
            R=Counter({a:-3*n+4*a[d]+2*sum(a[r] for r,t in ops)})
            okay=True
            for r,t in ops:
                for u,sgn in ((d,-1),(t,1)):
                    key=r,u
                    if key not in cache:
                        b=list(a);b[r]-=1;b[u]+=1;b=tuple(b)
                        if not converges(b,n):cache[key]=None
                        else:cache[key]=orbit(b)
                    b=cache[key]
                    if b is None:
                        okay=False;break
                    if b not in known:
                        known[b]=min(sum(b[e] for e in G)-n for G in INC)>0
                    if known[b]:R[b]+=sgn*(n-2*a[u]-2)
                if not okay:break
            if not okay:continue
            stats["strict"]+=1
            y=nrm(R)
            if not y:continue
            if all(b in active for b,w in y):
                stats["accepted"]+=1
                out.setdefault(y,(a,v,j))
    print("additional strict same-pole rows confined to existing narrow labels",len(out),
          "widths",sorted(Counter(map(len,out)).items()),"candidate counts",dict(stats),"seconds",round(monotonic()-START,2),flush=True)
    return out


import numpy as np
def max_comp(S):
    G=defaultdict(list);rows=list(S);seen=set();big=((),())
    for j,r in enumerate(rows):
        for a,w in r:G[a].append(j)
    for a in sorted(G):
        if a in seen:continue
        Q=[a];seen.add(a);rs=set()
        for b in Q:
            for j in G[b]:
                if j in rs:continue
                rs.add(j)
                for c,w in rows[j]:
                    if c not in seen:seen.add(c);Q.append(c)
        if len(Q)>len(big[0]):big=sorted(Q),sorted(rows[j] for j in rs)
    return big

def bounded_rank(A,prime):
    H=np.asarray(A,dtype=np.int64).copy()%prime
    m,n=H.shape
    perm=np.arange(m)
    rank=0;pivs=[];det=1
    for j in range(n):
        inds=np.flatnonzero(H[rank:,j])
        if not len(inds):continue
        k=rank+int(inds[0])
        if k!=rank:
            H[[k,rank]]=H[[rank,k]]
            perm[[k,rank]]=perm[[rank,k]]
        v=int(H[rank,j]);det=det*v%prime
        H[rank,j:]=(H[rank,j:]*pow(v,-1,prime))%prime
        H[rank+1:,j:]=(H[rank+1:,j:]-H[rank+1:,j,None]*H[rank,j:][None,:])%prime
        pivs.append(j);rank+=1
    free=sorted(set(range(n))-set(pivs))
    hits=[]
    if not free:hits=list(range(n))
    else:
        X=np.zeros((n,len(free)),dtype=np.int64)
        X[free,np.arange(len(free))]=1
        for i,j in reversed(list(enumerate(pivs))):X[j]=(-(H[i,j+1:]@X[j+1:]))%prime
        assert np.array_equal((np.asarray(A)[:3]@X)%prime, np.zeros((min(3,m),len(free))))
        hits=list(map(int,np.flatnonzero(~np.any(X,axis=1))))
    return rank,det,tuple(map(int,perm[:rank])),tuple(pivs),hits,free,X


from math import isqrt,lcm
def reconstruct(w,m,b):
    if w==0:return 0,1
    a,s=m,w;t,z=0,1
    while s>b:
        q=a//s;a,s=s,a-q*s;t,z=z,t-q*z
    if not z or not s or abs(z)>b or gcd(s,z)!=1 or gcd(z,m)!=1:return None
    if z<0:s,z=-s,-z
    assert (s-w*z)%m==0
    return s,z
S=support(19,9);C=add_position(S)
U=S|C
assert (len(S),len(C),len(U))==(643,1396,2035)
if "--export" in __import__("sys").argv:
    print("kind\tsource\tkey1\tkey2\tcoefficient_rows")
    for row,(a,j,k) in sorted(U.items()):
        kind="position" if row in C else "shift combination"
        print(kind,''.join(map(str,a)),j,k,','.join(''.join(map(str,b))+':'+str(v) for b,v in row),sep="\t")
    raise SystemExit(0)
E0,z0=component_test(U,cap=47)
assert sum(i[2]*m for i,m in E0.items())==96 and not z0
X,Y=max_comp(U)
assert (len(X),len(Y))==(1337,1882);ix={x:i for i,x in enumerate(X)}
A=np.zeros((len(Y),len(X)),dtype=np.int16)
rr=[]
for j,row in enumerate(Y):
    r=tuple((ix[a],w) for a,w in row)
    rr.append(r)
    for k,v in r:A[j,k]=v
P=None;mod=1;R=None;K={};hs=sha256()
for p in (1009,1013,10007,10009,10037):
    r,e,ids,cols,hits,free,Q=bounded_rank(A,p)
    print("prime",p,r,e,"seconds",round(monotonic()-START,2),flush=True)
    if P is None:
        P=free;R=Q.copy();mod=p
    else:
        if free!=P:
            print("different free order; skip",p,flush=True)
            continue
        R+=mod*(((Q-R%p)*pow(mod,-1,p))%p);mod*=p
    b=isqrt(mod//2);limit=0
    for j in range(len(P)):
        if j in K:continue
        W=[reconstruct(int(v),mod,b) for v in R[:,j]]
        if any(x is None for x in W):continue
        d=lcm(*(v for x,v in W))
        V=tuple(x*(d//v) for x,v in W)
        if any(sum(c*V[i] for i,c in row) for row in rr):continue
        assert all(V[i]==(d if k==j else 0) for k,i in enumerate(P))
        K[j]=(d,V);limit=max(limit,d)
    print("rational kernel reconstruction modulus",mod,"verified",len(K),"of",len(P),
          "largest newly verified clearing denominator",limit,"seconds",round(monotonic()-START,2),flush=True)
    if len(K)==len(P):break
for j,(d,V) in sorted(K.items()):
    hs.update((str(j)+"\t"+str(d)+"\t"+",".join(f"{i}:{v}" for i,v in enumerate(V) if v)+"\n").encode())
active={i for d,V in K.values() for i,v in enumerate(V) if v}
print("kernel summary",len(K),len(active),"rank interval",r,len(X)-len(K),"sha",hs.hexdigest(),flush=True)

assert len(K)==288 and r==1049 and len(active)==1337
assert hs.hexdigest()=="d62bc25ea7ae3aa2d35337dcab12db861780b14b32898de2978cc17ccf310a0f"

