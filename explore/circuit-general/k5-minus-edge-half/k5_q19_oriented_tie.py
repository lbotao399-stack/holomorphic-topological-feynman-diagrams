#!/usr/bin/env python3
"""Exact q19 oriented position triangular refinements."""
from k5_q15_geometry import enumeration,orbit,converges,INC,POS
from collections import defaultdict

from collections import Counter
from hashlib import sha256
from itertools import permutations
from time import monotonic
start=monotonic()
def deficits(a,n):return tuple(sum(a[e] for e in g)-n for g in INC)

def make_move(a,r,u):
    b=list(a);b[r]-=1;b[u]+=1;return tuple(b)

def allowed(a,n,d,v,j):
    e=POS[tuple(sorted((v,j)))]
    ops=tuple((k,POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
              for k in range(5) if k not in (v,j))
    if a[e]>=n//2 or any(a[r]<=1 or a[t]>=n//2 for k,r,t in ops):return None
    L=[]
    for k,r,t in ops:
        for u,sgn,dec in ((e,-1,k),(t,1,v)):
            b=make_move(a,r,u)
            if not converges(b,n):return None
            q=list(d);q[j]+=1;q[dec]-=1
            assert max(q)==max(d)+1
            L.append((b,sgn*(n-2*a[u]-2),tuple(sorted(q))))
    coeff=-3*n+4*a[e]+2*sum(a[r] for k,r,t in ops)
    assert coeff and coeff%2
    return coeff,L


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

def tie(a,d,ts,n):
    M=max(d);m=n//2;par=tuple(sorted(d));R=[None,None];p=None
    for j in range(5):
        if d[j]==M:
            for v in range(5):
                if v!=j and quick(a,d,j,v,m,ts):return ((v,j,0),)*2
    for j in range(5):
        if d[j]!=M-1:
            continue
        for v in range(5):
            if v==j or not quick(a,d,j,v,m,ts):continue
            e=POS[tuple(sorted((v,j)))];coeff=-3*n+4*a[e]+2*sum(a[POS[tuple(sorted((v,k)))]] for k in range(5) if k not in (v,j))
            C=Counter({a:coeff})
            for k in range(5):
                if k in (v,j):continue
                r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
                if d[k]==M:
                    b=orbit(make_move(a,r,e));assert tuple(sorted(deficits(b,n)))==par
                    C[b]-=n-2*a[e]-2
                if d[v]==M:
                    b=orbit(make_move(a,r,t));assert tuple(sorted(deficits(b,n)))==par
                    C[b]+=n-2*a[t]-2
            if not C[a]:continue
            Q=[b for b,w in C.items() if w and b!=a]
            if R[0] is None and all(b<a for b in Q):R[0]=(v,j,1)
            if R[1] is None and all(b>a for b in Q):R[1]=(v,j,1)
            if all(R):break
        if all(R):break
    return tuple(R)
def scan_tie(n):
    D=enumeration(n);scores=defaultdict(lambda:[0,0,0]);keys=defaultdict(lambda:[[],[]]);start=monotonic()
    for a in sorted(D):
        d=deficits(a,n)
        if min(d)<=0:continue
        par=tuple(sorted(d));ts=[sum(a[e] for e in t) for t in TES]
        r=tie(a,d,ts,n)
        for k,p in enumerate(r):
            if p:scores[par][k]+=1;keys[par][k].append((a,p))
        if r[0] and r[0][2]==0:scores[par][2]+=1
    calc=sum(max(x[0],x[1]) for x in scores.values());base=sum(x[2] for x in scores.values())
    h=sha256()
    for par,x in sorted(scores.items()):
        k=int(x[1]>x[0])
        h.update((str(par)+"\t"+str(k)+"\n").encode())
        for a,p in keys[par][k]:
            h.update(("".join(map(str,a))+"\t"+":".join(map(str,p))+"\n").encode())
    print("tie oriented",n,"strict",base,"tie optimized",calc,"gain",calc-base,"sha",h.hexdigest(),"seconds",round(monotonic()-start,2),flush=True)
scan_tie(19)
