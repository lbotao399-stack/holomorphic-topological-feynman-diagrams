#!/usr/bin/env python3
"""Exact q19 rational membership for 477 first-two-pocket labels; no global factor."""
from k5_q15_geometry import enumeration,orbit,converges,INC,POS
#!/usr/bin/env python3
"""Exact three-layer census of the first two positive-deficit K5 pockets."""
from collections import Counter
from itertools import combinations,permutations

E=tuple(combinations(range(5),2))
POS={e:i for i,e in enumerate(E)}
def edge_perm(perm):
    return tuple(POS[tuple(sorted((perm[i],perm[j])))] for i,j in E)
def group(h,pocket):
    low=(0,1,2,4) if h==3 and pocket==1 else (0,1,2)
    high=tuple(i for i in range(5) if i not in low)
    perms=[]
    for p in permutations(low):
        for q in (tuple(permutations(high)) if pocket==2 else (high,)):
            v=list(range(5))
            for i,j in zip(low+high,p+q):
                v[i]=j
            perms.append(edge_perm(v))
    return perms

def selected(h,pocket):
    for A in (h+1,h+2,h+3):
        e=A-3
        for x in range(1,h+1):
            for y in range(1,h+1):
                z=A-x-y
                if not 1<=z<=h:continue
                xr=(x+y-2,x+z-2,y+z-2)
                # alpha_iH = h-p_i; alpha_iL = h-(row_i-p_i).
                P=A-4 if pocket==1 else A-3
                lo=tuple(max(0,r-(h-1)) for r in xr)
                hi=tuple(min(h-1,r) for r in xr)
                for p0 in range(lo[0],hi[0]+1):
                    for p1 in range(lo[1],hi[1]+1):
                        p=(p0,p1,P-p0-p1)
                        if not lo[2]<=p[2]<=hi[2]:continue
                        q=tuple(r-v for r,v in zip(xr,p))
                        if pocket==1 and A==h+3 and any(e0==1 and not q[k] for e0,k in ((x,2),(y,1),(z,0))):
                            continue
                        yield A,(x,y,h-p[0],h-q[0],z,h-p[1],h-q[1],h-p[2],h-q[2],e)
def counts(h,pocket):
    transforms=group(h,pocket)
    lab=Counter()
    fixed=Counter()
    for A,a in selected(h,pocket):
        lab[A]+=1
        for g in transforms:
            if all(a[i]==a[j] for i,j in enumerate(g)):
                fixed[A]+=1
    scale=5 if h==3 and pocket==1 else 20 if pocket==1 else 10
    if h==3 and pocket==1:
        # There are four deficit-one vertices; their permutations do not
        # preserve the selected marked triangle. Only the total strata sum
        # has a Burnside orbit count in this exceptional case.
        assert sum(fixed.values())%len(transforms)==0
        return ((sum(fixed.values())//len(transforms),scale*sum(lab.values())),)
    assert all(x%len(transforms)==0 for x in fixed.values())
    return tuple((fixed[A]//len(transforms),scale*lab[A]) for A in (h+1,h+2,h+3))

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

import sympy as sy
from sympy.polys.domains import ZZ
from sympy.polys.matrices import DomainMatrix
from collections import defaultdict
n=19;m=9
X={orbit(a) for j in (1,2) for A,a in selected(m,j)}
assert len(X)==819 and all(converges(a,n) and min(deficits(a,n))>0 for a in X)
W=set();sources=set();pat=(0,1,1,m-1,m)
for a in sorted(X):
    d=deficits(a,n);low=[v for v in range(5) if d[v]==1];high=[v for v in range(5) if d[v]>1]
    for j in low:
        for v in high:
            k=next(u for u in high if u!=v)
            x=list(a);x[EID[tuple(sorted((v,k)))]]+=1;x[EID[tuple(sorted((j,k)))]]-=1;x=tuple(x)
            if tuple(sorted(deficits(x,n)))==pat and converges(x,n):W.add(orbit(x))
        for v in low:
            if v==j:continue
            for k in high:
                x=list(a);x[EID[tuple(sorted((v,k)))]]+=1;x[EID[tuple(sorted((v,j)))]]-=1;x=tuple(x)
                if tuple(sorted(deficits(x,n)))==pat and converges(x,n):W.add(orbit(x))
h=m-1
for x in range(1,h+1):
    for y in range(1,h+1):
        z=m-x-y
        if not 1<=z<=h:continue
        rr=(x+y-1,x+z-1,y+z-2)
        for a in range(rr[0]+1):
            for b in range(rr[1]+1):
                p=(a,b,h-1-a-b)
                if not 0<=p[2]<=rr[2]:continue
                q=tuple(r-v for r,v in zip(rr,p))
                u=(x,y,h-p[0],h-q[0],z,h-p[1],h-q[1],h-p[2],h-q[2],h)
                if converges(u,n-2):sources.add(orbit(u))
assert len(sources)==146
print("targeted domain",len(X),"direct-root sources",len(W),"lower special sources",len(sources),flush=True)
def posrow(a,d,v,j):
    e=POS[tuple(sorted((v,j)))];R=Counter()
    if min(d)>0:
        R[a]=-3*n+4*a[e]+2*sum(a[POS[tuple(sorted((v,k)))]] for k in range(5) if k not in (v,j))
    for k in range(5):
        if k in (v,j):continue
        r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
        for u,sgn in ((e,-1),(t,1)):
            b=make_move(a,r,u);assert converges(b,n)
            if min(deficits(b,n))>0:R[orbit(b)]+=sgn*(n-2*a[u]-2)
    y=nrm(R)
    return y if y and all(b in X for b,w in y) else ()

def add_pos(Q,pool,kind):
    for a in sorted(pool):
        d=deficits(a,n);ts=tuple(sum(a[e] for e in t) for t in TES)
        for j in range(5):
            if kind=="pocket" and d[j]<=1:continue
            if kind=="direct root" and d[j]!=0:continue
            for v in range(5):
                if v==j or not quick(a,d,j,v,m,ts):continue
                r=posrow(a,d,v,j)
                if r:Q.setdefault(r,(kind,a,v,j))
S={};types=Counter()
add_pos(S,X,"pocket")
print("pocket strict rows",len(S),Counter(map(len,S)),flush=True)
add_pos(S,W,"direct root")
print("combined position",len(S),Counter(t[0] for t in S.values()),flush=True)
for a in sorted(sources):
    d=deficits(a,n-2);k=d.index(1)
    z=tuple(i for i in range(5) if d[i]==0);i,j=(u for u in range(5) if d[u]==m-1)
    eAB=EID[tuple(sorted((i,j)))]; z0,z1=(EID[tuple(sorted((w,k)))] for w in z)
    R=[Counter() for _ in range(3)]
    for C,deg in T:
        if any(x+2<=y for x,y in zip(d,deg)):continue
        raw=tuple(x+(l in C) for l,x in enumerate(a));assert converges(raw,n)
        b=orbit(raw)
        if eAB in C:R[0][b]+=1
        if z0 not in C:R[1][b]+=1
        if z1 not in C:R[2][b]+=1
    for k,r in enumerate(R):
        row=nrm(r)
        assert all(b in X for b,v in row)
        S.setdefault(row,("marked shift" if k==0 else "ordinary−mark",a,(eAB,z0,z1)[k],-1))
print("all pocket bridge rows",len(S),Counter(t[0] for t in S.values()),Counter(map(len,S)),flush=True)

def comp_check(S):
    labels=defaultdict(list);R=list(S);B=[]
    for i,r in enumerate(R):
        for a,w in r:labels[a].append(i)
    seen=set();stats=Counter();witnesses=[]
    for a in sorted(labels):
        if a in seen:continue
        Q=[a];seen.add(a);I=set()
        for b in Q:
            for i in labels[b]:
                if i in I:continue
                I.add(i)
                for a,x in R[i]:
                    if a not in seen:seen.add(a);Q.append(a)
        rows=[R[i] for i in sorted(I)];cols=sorted(Q);D={a:k for k,a in enumerate(cols)}
        A=DomainMatrix({i:{D[a]:c for a,c in r} for i,r in enumerate(rows)},(len(rows),len(cols)),ZZ)
        E,piv=A.rref()
        sol=[next(iter(s)) for s in E.rep.to_sdm().values() if len(s)==1]
        stats[len(cols),len(rows),len(piv),len(sol)]+=1
        if sol:
            q=sol[0];target=cols[q]
            H=A.to_Matrix().T;v=sy.zeros(len(cols),1);v[q]=1
            ans,par=H.gauss_jordan_solve(v);ans=ans.subs({w:0 for w in par})
            non=[(x,S[rr],rr) for x,rr in zip(ans,rows) if x]
            witnesses.append((len(non),target,non,len(cols),len(rows),len(sol)))
    print("EXACT POCKET components",sum(stats.values()),"rows",len(R),"cols",len(labels),"rank",sum(k[2]*v for k,v in stats.items()),"units",sum(k[3]*v for k,v in stats.items()),"detailed",sorted(stats.items()),flush=True)
    if witnesses:
        print("SHORTEST INDIVIDUAL EXACT WITNESS",min(witnesses,key=lambda a:(a[0],a[1])),flush=True)

from sympy.polys.domains import QQ

def fiber(a):
    ids=[i for i,x in enumerate(deficits(a,n)) if x==1];assert len(ids)==3
    return tuple(sorted(a[EID[tuple(sorted(e))]] for e in combinations(ids,2)))

def sparse_rank(rows,cols):
    ix={a:j for j,a in enumerate(cols)}
    A=DomainMatrix({i:{ix[a]:QQ.convert(c) for a,c in r if c} for i,r in enumerate(rows) if r},(len(rows),len(cols)),QQ)
    R,piv=A.rref()
    return R.rep.to_sdm(),piv

def lincomb(rows,w):
    x=defaultdict(lambda:sy.S(0))
    for r,v in zip(rows,w):
        if not v:continue
        for a,z in r:x[a]+=v*z
    return {k:v for k,v in x.items() if v}

def coeff_solve(rows,k,target):
    A=sy.Matrix([[dict(r).get(a,0) for a in k] for r in rows])
    _,ind=A.T.rref()
    if not ind:
        assert not target
        return [0]*len(rows)
    M=A[list(ind),:]
    _,pivot=M.rref()
    rhs=sy.Matrix([target.get(k[j],0) for j in pivot])
    Z=M[:,list(pivot)].T.inv()*rhs
    w=[sy.S(0)]*len(rows)
    for i,x in zip(ind,Z):w[i]=x
    assert lincomb(rows,w)==target
    return w

local=defaultdict(list);cols=defaultdict(list);bridge=[]
for a in sorted(X):cols[fiber(a)].append(a)
for r in sorted(S):
    F={fiber(a) for a,c in r}
    if len(F)==1:local[next(iter(F))].append(r)
    else:bridge.append(r)
ex={};free=[];rank0=0
for f,C in sorted(cols.items()):
    rr,ps=sparse_rank(local[f],C)
    rank0+=len(ps);is_piv=set(ps)
    for i,a in enumerate(C):
        if i not in is_piv:ex[a]={a:sy.S(1)};free.append(a)
    for t,j in enumerate(ps):
        a=C[j]
        ex[a]={C[k]:-sy.Rational(z.numerator,z.denominator) for k,z in rr[t].items() if k!=j}
    assert all(sum(ex[a].get(x,0)*c for a,c in r)==0 for r in local[f] for x in C if x in free)
print("fiber elimination",len(cols),"rank",rank0,"free",len(free),"bridge rows",len(bridge),"seconds",round(monotonic()-start,2),flush=True)
def exp(r):
    K=defaultdict(lambda:sy.S(0))
    for a,c in r:
        for b,w in ex[a].items():K[b]+=c*w
    return {b:u for b,u in K.items() if u}
Y=[exp(r) for r in bridge];free=sorted(free)
if len(free)>400:raise ArithmeticError("reduced bridge dimension cap")
R,ps=sparse_rank([tuple(r.items()) for r in Y],free)
pure={free[j]:{free[k]:sy.Rational(z.numerator,z.denominator) for k,z in R[t].items()} for t,j in enumerate(ps)}
def reduce(r):
    r=dict(r)
    for a,s in pure.items():
        x=r.get(a,0)
        if x:
            for b,c in s.items():
                z=r.get(b,0)-x*c
                if z:r[b]=z
                elif b in r:del r[b]
    return r
U=[a for a in sorted(X) if not reduce(ex[a])]
print("bridge exact rank",len(ps),"total rank",rank0+len(ps),"total nullity",len(free)-len(ps),
      "FORCED INDIVIDUAL",len(U),["".join(map(str,a)) for a in U[:30]],"seconds",round(monotonic()-start,2),flush=True)

H=sha256()
for row,(kind,a,v,j) in sorted(S.items()):
    st=kind+"\t"+"".join(map(str,a))+"\t"+str(v)+"\t"+str(j)+"\t"
    H.update((st+",".join("".join(map(str,b))+":"+str(c) for b,c in row)+"\n").encode())
print("POCKET_ROWS_SHA",H.hexdigest(),flush=True)
assert (len(S),len(cols),rank0,len(free),len(bridge),len(ps),len(U))==(2793,29,670,149,1409,141,477)
labels="\n".join("".join(map(str,a)) for a in U)+"\n"
print("FORCED_SHA",sha256(labels.encode()).hexdigest(),flush=True)
print("FORCED_DUMP"," ".join(labels.split()),flush=True)
def witness(target):
    bcoef=coeff_solve([tuple(y.items()) for y in Y],free,ex[target]) if ex[target] else [0]*len(Y)
    W=lincomb(bridge,bcoef)
    W={a:-v for a,v in W.items()};W[target]=W.get(target,0)+1
    W={a:v for a,v in W.items() if v}
    allrows=[r for r,v in zip(bridge,bcoef) if v];allcoef=[v for v in bcoef if v]
    chunks=defaultdict(dict)
    for a,v in W.items():chunks[fiber(a)][a]=v
    for f,Xf in chunks.items():
        K=coeff_solve(local[f],cols[f],Xf)
        allrows.extend(r for r,v in zip(local[f],K) if v)
        allcoef.extend(v for v in K if v)
    assert lincomb(allrows,allcoef)=={target:sy.S(1)}
    print("INDIVIDUAL EXACT CERTIFICATE",''.join(map(str,target)),"nonzero rows",len(allrows),flush=True)
    for r,v in zip(allrows,allcoef):
        print("W",v,S[r],r,flush=True)

for target in (tuple(map(int,'1289889282')),tuple(map(int,'1289899281'))):
    assert target in U
    witness(target)
