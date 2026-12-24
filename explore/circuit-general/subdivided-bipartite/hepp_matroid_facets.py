"""Exact flacet candidates for the global projected-frame boundary reduction."""
from collections import Counter

def graph(duplicate=False):
    fam=((0,2,3),(1,2,3),(0,2,3),(1,2,3)) if duplicate else ((0,1,2),(0,1,3),(0,2,3),(1,2,3))
    seed=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
    extra=tuple((i,j) for j in (8,9) for i in range(4))
    C=seed+extra
    S=(13,14,17,18)
    E=(C[0],)+tuple(e for j,k in enumerate(S) for e in ((C[k][0],10+j),(10+j,C[k][1])))+tuple(C[e] for e in range(1,len(C)) if e not in S)
    return E

def mconn(edges):
    """Connected cycle matroid (loops and bridges singleton components)."""
    m=len(edges)
    if m<=1:return m==1
    if any(i==j for i,j in edges):return False
    V=set(v for e in edges for v in e); nb={i:set() for i in V}
    for i,j in edges:
        nb[i].add(j);nb[j].add(i)
    def conn(rem=None):
        S=V-{rem};a=next(iter(S));seen={a};work=[a]
        while work:
            for b in nb[work.pop()]:
                if b in S and b not in seen:
                    seen.add(b);work.append(b)
        return seen==S
    return conn() and all(conn(v) for v in V)

def candidates(E):
    n=max(max(e) for e in E)+1;N=len(E)
    kept=set(); trials=0
    for mask in range(1,(1<<n)-1):
        ins=tuple(j for j,(a,b) in enumerate(E) if (mask>>a&1) and (mask>>b&1))
        if not ins:continue
        W={v for e in ins for v in E[e]}
        if sum(1<<v for v in W)!=mask:continue
        ein=[E[e] for e in ins]
        if not mconn(ein):continue
        trials+=1
        C=[tuple(-1 if (mask>>a&1) else a for a in e) for j,e in enumerate(E) if j not in ins]
        if mconn(C):kept.add(ins)
    for j in range(N):
        S=tuple(i for i in range(N) if i!=j)
        if mconn([E[i] for i in S]):kept.add(S)
    return kept,trials

for d in (False,True):
    E=graph(d);K,c=candidates(E)
    N=len(E);V=max(max(e) for e in E)+1
    assert N==25 and V==14 and mconn(E)
    good=Counter()
    for T in K:
        W={v for i in T for v in E[i]}
        loops=len(T)-len(W)+1
        good[len(T),loops]+=1
    print('duplicate' if d else 'four distinct','diagram; credible contributing facets',len(K),
          'of',2**N-2,'connected restrictions',c,flush=True)
    z=Counter()
    for T in K:
        W={v for i in T for v in E[i]}
        nc=12-(len(T)-len(W)+1)
        if len(T)==24: z['single-loop complement']+=1
        elif set(range(4))<=W and nc>len(set(range(10,14))-W): z['insufficient virtual sources']+=1
    print(z, 'remaining', len(K)-sum(z.values()))
