#!/usr/bin/env python3
"""Exact source-local upper canonical alias audit, no global factor."""
from k5_q15_geometry import enumeration,orbit,INC

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd
from time import monotonic
from hashlib import sha256
import k5_q7 as base
ED=tuple(combinations(range(5),2));ID=tuple(range(10));start=monotonic()
TD={}
for C in base.COTREES:
    T=frozenset(j for j in range(10) if j not in C)
    d=tuple(sum(i in ED[j] for j in T) for i in range(5));TD[T]=d
def independent(R):
    B={};lo=[]
    for i,r in enumerate(R):
        x={j:v for j,v in enumerate(r) if v}
        while x:
            j=min(x)
            if j not in B:
                g=gcd(*x.values());x={k:v//g for k,v in x.items()}
                B[j]=x;lo.append(i);break
            b=B[j];v=x[j];w=b[j]
            x={k:w*x.get(k,0)-v*b.get(k,0) for k in x.keys()|b.keys()}
            x={k:s for k,s in x.items() if s}
            if x:
                g=gcd(*x.values());x={k:s//g for k,s in x.items()}
    return tuple(lo)

from collections import defaultdict
import sympy as sy
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import ZZ
from math import lcm
CS=tuple(tuple(sorted(C)) for C in base.COTREES)
CM=tuple(sum(1<<i for i in C) for C in CS);IDM={x:i for i,x in enumerate(CM)}
DEG=tuple(tuple(sum(i in ED[j] for j in range(10) if j not in C) for i in range(5)) for C in CS)
P=tuple(base.AUTOS)
ACT=tuple(tuple(sum(1<<j for j in range(10) if C&(1<<p[j])) for C in CM) for p in P)
IP=tuple(P.index(ID) for i in range(1))[0]
@lru_cache(None)
def good(d):return tuple(i for i,b in enumerate(DEG) if all(x+2>y for x,y in zip(d,b)))
def near(a):
    stab=[];extra=[]
    for j,p in enumerate(P):
        if j==IP:
            stab.append(j);continue
        m=z=0
        for i,k in enumerate(p):
            t=a[k]-a[i]
            if t==1:m|=1<<i
            elif t==-1:z|=1<<i
            elif t:break
        else:
            if m or z:extra.append((j,m,z))
            else:stab.append(j)
    return tuple(stab),tuple(extra)
def grp(d,G,extra):
    V=good(d);present=set(V)
    par=list(range(125))
    def find(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    def join(x,y):
        a,b=find(x),find(y)
        if a==b:return False
        par[max(a,b)]=min(a,b);return True
    for j in G:
        if j==IP:continue
        p=ACT[j]
        for i in V:join(i,IDM[p[i]])
    fell=0
    for j,m,z in extra:
        p=ACT[j]
        for i in V:
            w=p[i]
            if w&m or w&z!=z:continue
            k=IDM.get((w|m)^z)
            if k is not None:
                assert k in present
                fell+=int(join(i,k))
    D=defaultdict(list)
    for i in V:D[find(i)].append(i)
    return tuple(tuple(v) for v in D.values()),fell
@lru_cache(None)
def stab_rank(d,G):
    E,_=grp(d,G,())
    M=[tuple(sum(int(CM[j]&(1<<i)>0) for j in C) for C in E) for i in range(10)]
    return len(independent(M))

def pure_rows(a,d,E):
    B=defaultdict(list)
    for i,X in enumerate(E):
        D=tuple(sorted(x+2-y for x,y in zip(d,DEG[X[0]])))
        assert all(tuple(sorted(x+2-y for x,y in zip(d,DEG[j])))==D for j in X)
        B[D].append(i)
    M=tuple(tuple(sum(int(bool(CM[j]&(1<<i))) for j in C) for C in E) for i in range(10))
    rank=len(independent(M));out=[]
    for tar,V in B.items():
        vv=set(V)
        N=[tuple(row[i] for i in range(len(E)) if i not in vv) for row in M]
        r=len(independent(N))
        if r==rank:continue
        K=sy.Matrix(N).T.nullspace()
        if not K:continue
        rows=[]
        for k in K:
            w=[sum(k[j]*M[j][i] for j in range(10)) for i in V]
            if not any(w):continue
            # choose original mark combination and canonicalize only support reps
            den=lcm(*(int(x.q) for x in w),*(int(x.q) for x in k))
            W=tuple(int(x*den) for x in k)
            row=Counter()
            for i,u in zip(V,w):
                if u:
                    C=CM[E[i][0]]
                    b=orbit(tuple(ai+int(bool(C&(1<<e))) for e,ai in enumerate(a)))
                    row[b]+=int(den*u)
            rr=tuple(sorted((b,w) for b,w in row.items() if w))
            if rr:
                f=gcd(*(x for b,x in rr));f=f if rr[0][1]>0 else -f
                rows.append(tuple((b,e//f) for b,e in rr))
        if rows:out.append((tar,tuple(rows)))
    return rank,out
def run(n):
    ct=Counter();R=defaultdict(set);ex={};units=set()
    low=enumeration(n-2)
    for a,lbl in sorted(low.items()):
        d=tuple(sum(a[e] for e in g)-(n-2) for g in INC)
        if min(d)<0:continue
        cap=tuple(min(3,t) for t in d)
        G,X=near(a);assert len(G)*lbl==120
        old=stab_rank(cap,G) if len(G)>1 else (10,9,7)[d.count(0)]
        ct["sources"]+=1
        ct["index rank before"]+=old
        E,fell=grp(cap,G,X) if X else ((),0)
        if X:ct["near outside stab"]+=1
        if ct["controls"]<56:
            if not E:E=grp(cap,G,X)[0]
            C=defaultdict(set)
            for j in good(cap):
                b=orbit(tuple(ai+int(bool(CM[j]&(1<<k))) for k,ai in enumerate(a)))
                C[b].add(j)
            assert set(map(frozenset,E))==set(map(frozenset,C.values()))
            ct["controls"]+=1
        if not fell:ct["index rank after"]+=old;continue
        ct["actual alias"]+=1
        ct["extra union count"]+=fell
        r,rows=pure_rows(a,d,E)
        assert r<=old
        ct["index rank after"]+=r
        if rows:
            ct["pure source count"]+=1
            for tar,Y in rows:
                R[tar].update(Y)
                ex.setdefault(tar,(a,Y[0]))
                for W in Y:
                    if len(W)==1:units.add(W[0][0])
    assert ct['index rank before']==ct['index rank after']==926585
    assert ct['actual alias']==26620 and ct['extra union count']==111284
    assert not R
    print("actual canonical local",n,sorted(ct.items()),"seconds",round(monotonic()-start,2),flush=True)
    for d,Y in sorted(R.items()):
        cols=sorted({a for T in Y for a,w in T});ix={a:i for i,a in enumerate(cols)}
        A=DomainMatrix({i:{ix[a]:w for a,w in row} for i,row in enumerate(sorted(Y))},
                  (len(Y),len(cols)),ZZ)
        Z,piv=A.rref()
        u=[cols[next(iter(r))] for r in Z.rep.to_sdm().values() if len(r)==1]
        units.update(u)
        print("pure exact stratum",d,"rows",len(Y),"columns",len(cols),"rank",len(piv),"units",len(u),
              "example",ex[d],flush=True)
    print("total units",len(units),["".join(map(str,a)) for a in sorted(units)],flush=True)
run(19)
