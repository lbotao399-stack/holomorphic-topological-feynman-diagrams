#!/usr/bin/env python3
"""Exact minimal-gap-star oriented position rank; no matrix factor."""
from k5_q15_geometry import enumeration,orbit,converges,INC,POS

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
def scan(n):
    assert n%2
    m=n//2
    D=sorted((-max(d),a,d) for a in enumeration(n) if min(d:=deficits(a,n))>0)
    P=Counter();N=Counter();exact={};terminal=Counter();labels={};hs=sha256();check=0
    for weight,a,d in D:
        big=-weight;par=tuple(sorted(d));N[big]+=1
        ts=tuple(sum(a[e] for e in x) for x in TES)
        first=None
        for j,x in enumerate(d):
            if x!=big:continue
            for v in range(5):
                if v==j:continue
                works=quick(a,d,j,v,m,ts)
                if check<2200:
                    assert works==(allowed(a,n,d,v,j) is not None)
                    check+=1
                if not works:continue
                if first is None:first=(v,j)
                jv=EID[tuple(sorted((v,j)))]; c=n-2*a[jv]-2
                _,_,K=core[j,v]
                sums=Counter()
                if d[v]>1:
                    sums[d[v]]+=sum(n-2*a[EID[tuple(sorted((j,k)))]]-2 for k in K)
                for k in K:
                    if d[k]>1:sums[d[k]]-=c
                unsure=False
                q=list(d);q[j]+=1
                for k,w in sums.items():
                    if not w:continue
                    z=q.copy();z[z.index(k)]-=1
                    if tuple(sorted(z)) not in exact:
                        unsure=True;break
                if unsure:continue
                alpha,L=allowed(a,n,d,v,j)
                R=Counter()
                for b,c,e in L:
                    if e[0]>0:
                        z=orbit(b)
                        if z not in exact.get(e,set()):R[z]+=c
                if not any(R.values()):
                    exact.setdefault(par,set()).add(a);labels[a]=(v,j,alpha)
        if first is not None:
            P[big]+=1
            hs.update((''.join(map(str,a))+'\t'+str(first[0])+':'+str(first[1])+'\n').encode())
        else:terminal[par]+=1
    print("oriented",n,len(D),sum(P.values()),"remaining",sum(terminal.values()),
          "by maxdef",[(k,N[k],P[k]) for k in sorted(N)],"individual",len(labels),"sha",hs.hexdigest(),
          "formula checks",check,"seconds",round(monotonic()-start,2),flush=True)
    print("first individual",list(labels.items())[:12],flush=True)
    print("largest terminal strata",terminal.most_common(8),flush=True)
    assert sum(P.values())=={15:4395,19:56416}[n] and not labels
scan(15)
scan(19)
