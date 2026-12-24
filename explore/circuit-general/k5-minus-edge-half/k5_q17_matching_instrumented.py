
"""Exploratory q17 same-pole local rank; no presumed global upper bound."""
from collections import Counter,defaultdict,deque
from math import gcd
from fractions import Fraction as F
from itertools import permutations
from heapq import heapify,heappush,heappop
import sys
from resource import getrusage,RUSAGE_SELF
from time import monotonic
START=monotonic()
import k5_q7 as base
from k5_q15_geometry import enumeration,orbit,direct_kind,POS,E

n=17
P=1009


def original_rows(dom,where,fix):
    choices=[]
    for v,j in permutations(range(5),2):
        d=POS[tuple(sorted((v,j)))]
        ops=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
                  for k in range(5) if k not in (v,j))
        choices.append((d,ops))
    for i,a in enumerate(dom):
        cache={}
        def shifted(r,t):
            k=(r,t)
            if k not in cache:
                b=list(a);b[r]-=1;b[t]+=1
                cache[k]=where.get(orbit(tuple(b)))
            return cache[k]
        for d,ops in choices:
            if a[d]>=n//2 or any(a[r]<=1 or a[t]>=n//2 for r,t in ops):
                continue
            row=Counter()
            if i not in fix:
                row[i]=-3*n+4*a[d]+2*sum(a[r] for r,t in ops)
            for r,t in ops:
                for z,mul in ((d,-1),(t,1)):
                    k=shifted(r,z)
                    if k is None:break
                    if k not in fix:row[k]+=mul*(n-2*a[z]-2)
                else:continue
                break
            else:
                row={j:c for j,c in row.items() if c}
                if row:
                    o=tuple(sorted(row.items()))
                    g=gcd(*row.values())
                    if o[0][1]<0:g=-g
                    yield tuple((j,c//g) for j,c in o)


def local_peel(rows,size,fix):
    active=bytearray(1 if i not in fix else 0 for i in range(size))
    lengths=bytearray(len(row) for row in rows)
    at=[[] for i in range(size)]
    for r,row in enumerate(rows):
        for i,c in row:at[i].append(r)
    Q=deque(i for i,L in enumerate(lengths) if L==1)
    def mark(i):
        assert active[i]
        active[i]=0
        for r in at[i]:
            lengths[r]-=1
            if lengths[r]==1:Q.append(r)
    counts=[]
    while True:
        count=0
        while Q:
            r=Q.popleft()
            if lengths[r]!=1:continue
            i=next(i for i,c in rows[r] if active[i])
            mark(i);count+=1
        A=defaultdict(list)
        for r,row in enumerate(rows):
            if lengths[r]!=2:continue
            (i,a),(j,b)=((i,c) for i,c in row if active[i])
            if a%P and b%P:
                z=-a*pow(b,-1,P)%P
                A[i].append((j,z));A[j].append((i,pow(z,-1,P)))
        seen={};snap=[];sizes=[]
        for root in sorted(A):
            if root in seen:continue
            seen[root]=1;Q1=deque([root]);comp=[];full=False
            while Q1:
                i=Q1.popleft();comp.append(i)
                for j,z in A[i]:
                    x=seen[i]*z%P
                    if j in seen:
                        if seen[j]!=x:full=True
                    else:seen[j]=x;Q1.append(j)
            if full:snap.extend(comp);sizes.append(len(comp))
        counts.append((count,sorted(sizes)))
        print("peel wave",count,"blocks",sorted(sizes),"remaining before blocks",sum(active),flush=True)
        if not snap:break
        for i in snap:mark(i)
    return active,counts


def residual_rows(rows,active):
    left=[i for i,b in enumerate(active) if b]
    ix={i:j for j,i in enumerate(left)}
    projected=set()
    for row in rows:
        o=tuple((ix[i],c) for i,c in row if active[i])
        if not o:continue
        g=gcd(*(c for i,c in o))
        if o[0][1]<0:g=-g
        projected.add(tuple((i,c//g) for i,c in o))
    residual=sorted(projected,key=lambda row:(len(row),row))
    A=defaultdict(set)
    for r in residual:
        i=r[0][0]
        for j,c in r[1:]:
            A[i].add(j);A[j].add(i)
    comps=[];seen=set()
    for i in range(len(left)):
        if i in seen:continue
        Q=deque([i]);seen.add(i);size=0
        while Q:
            i=Q.popleft();size+=1
            for j in A[i]:
                if j not in seen:
                    seen.add(j);Q.append(j)
        comps.append(size)
    print("residual",len(left),"rows",len(residual),"components",Counter(comps),
          "row widths",Counter(map(len,residual)),flush=True)
    return left,ix,residual


def binary_basis(residual,target):
    piv={};basis=[]
    for r in residual:
        x=sum(1<<j for j,c in r if c%2)
        while x:
            j=(x&-x).bit_length()-1
            if j in piv:x^=piv[j]
            else:piv[j]=x;basis.append(r);break
        if len(basis)>=target:break
    return basis



def matching_basis(residual,length):
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    m=len(residual)
    I=np.fromiter((j for r in residual for j,c in r if c%P),dtype=np.int32)
    lens=np.fromiter((sum(c%P!=0 for j,c in r) for r in residual),dtype=np.int64,count=m)
    ptr=np.empty(m+1,dtype=np.int64);ptr[0]=0;np.cumsum(lens,out=ptr[1:])
    data=np.ones(len(I),dtype=np.int8)
    A=csr_matrix((data,I,ptr),shape=(m,length))
    match=maximum_bipartite_matching(A,perm_type="column")
    assert len(match)==m
    return [r for r,j in zip(residual,match) if j>=0]

def factor(basis):
    M={r:{i:c%P for i,c in row if c%P} for r,row in enumerate(basis)}
    C=defaultdict(set)
    for r,row in M.items():
        for j in row:C[j].add(r)
    H=[(len(row),r) for r,row in M.items()];heapify(H)
    out=[];width=updates=0
    peak=sum(map(len,M.values()))
    live=peak
    while H:
        cand=[];seen=set()
        while H and len(cand)<32:
            k,r=heappop(H)
            if r not in seen and r in M and len(M[r])==k and k:
                seen.add(r);cand.append((k,r))
        if not cand:break
        _,r,j=min((max(1,k-1)*(len(C[j])-1),r,j) for k,r in cand for j in M[r])
        for k,s in cand:
            if s!=r:heappush(H,(k,s))
        U=M.pop(r);live-=len(U);inv=pow(U.pop(j),-1,P)
        U={i:c*inv%P for i,c in U.items()}
        near=tuple(C[j]-{r});C[j].discard(r)
        for i in U:C[i].discard(r)
        out.append((j,U))
        width=max(width,len(U)+1)
        for s in near:
            R=M[s];oldlen=len(R);v=R.pop(j);C[j].discard(s)
            updates+=len(U)
            for i,c in U.items():
                t=(R.get(i,0)-v*c)%P
                if t:
                    if i not in R:C[i].add(s)
                    R[i]=t
                else:R.pop(i,None);C[i].discard(s)
            live+=len(R)-oldlen
            if R:heappush(H,(len(R),s))
            else:del M[s]
        peak=max(peak,live)
        if len(out)%1000==0:
            print('pivot',len(out),'width',width,'updates',updates,'live_fill',live,'peak_fill',peak,
                  'rss_KiB',getrusage(RUSAGE_SELF).ru_maxrss,'elapsed_s',round(monotonic()-START,1),flush=True)
    print('prime rank',len(out),'basis rows',len(basis),'width',width,'updates',updates,'peak_fill',peak,
          'rss_KiB',getrusage(RUSAGE_SELF).ru_maxrss,'elapsed_s',round(monotonic()-START,1),flush=True)
    return out


def projection(echelon,length):
    free=sorted(set(range(length))-{j for j,r in echelon})
    image={j:{i:1} for i,j in enumerate(free)}
    for j,r in reversed(echelon):
        v=Counter()
        for i,c in r.items():
            for k,h in image[i].items():v[k]-=c*h
        image[j]={i:c%P for i,c in v.items() if c%P}
    return free,image


def border(residual,free,image,where,ix):
    basis={}
    def add(R):
        o=Counter()
        for i,c in R:
            for j,b in image[i].items():o[j]+=c*b
        o={i:c%P for i,c in o.items() if c%P}
        while o:
            j=min(o);z=o.pop(j)
            if j not in basis:
                inv=pow(z,-1,P);basis[j]={i:c*inv%P for i,c in o.items()}
                return True
            for i,c in basis[j].items():
                x=(o.get(i,0)-z*c)%P
                if x:o[i]=x
                else:o.pop(i,None)
        return False
    for row in residual:add(row)
    print("master ranks from remaining position rows",len(basis),"of",len(free),flush=True)
    lower=sorted(enumeration(n-2))
    selected=[]
    for a in lower:
        cot=[]
        for C in base.COTREES:
            k=where[orbit(tuple(x+(i in C) for i,x in enumerate(a)))]
            if k in ix:cot.append((C,ix[k]))
        if not cot:continue
        for mark in (None,*range(10)):
            r=Counter(i for C,i in cot if mark is None or mark in C)
            if add(r.items()):selected.append(("".join(map(str,a)),mark))
            if len(basis)==len(free):
                print("selected lower q15 border",selected,flush=True)
                return selected,len(basis)
    print("selected incomplete border",selected,"rank",len(basis),flush=True)
    return selected,len(basis)


def main():
    from k5_q17_instrumentation import options,load_checked,after_factor
    args=options()
    reps=enumeration(n)
    dom=sorted(reps)
    where={a:i for i,a in enumerate(dom)}
    fix={i for i,a in enumerate(dom) if direct_kind(a,n)}
    dcounts=Counter(direct_kind(dom[i],n)[0] for i in fix)
    print("q17 orbits",len(dom),"labels",sum(reps.values()),"direct",dict(dcounts),flush=True)
    rows=sorted(set(original_rows(dom,where,fix)))
    print("distinct projected position rows",len(rows),flush=True)
    active,wave=local_peel(rows,len(dom),fix)
    left,ix,residual=residual_rows(rows,active)
    del rows
    if args.preprocess_only:
        return
    if args.load_echelon:
        ech=load_checked(args.load_echelon,dom,left,residual,n,P)
    else:
        basis=matching_basis(residual,len(left))
        print("structural matching preselection",len(basis),flush=True)
        ech=factor(basis)
    if after_factor(args,ech,dom,left,where,ix,residual,n,P):
        return
    if len(left)-len(ech)>512:
        print('structurally matched plan has too many unmatched rational directions for cheap projection',len(left)-len(ech),flush=True)
        return
    free,image=projection(ech,len(left))
    print("free rank border",len(free),"free labels",[dom[left[j]] for j in free],flush=True)
    selected,r=border(residual,free,image,where,ix)
    rank=len(ech)+r
    if len(free)==r:
        print("FULL_RANK_AFTER_POSITION_AND_Q15_BORDER",rank,len(left),flush=True)
    else:
        print("UNRESOLVED_FINAL",len(left)-rank,flush=True)


if __name__=="__main__":
    main()
