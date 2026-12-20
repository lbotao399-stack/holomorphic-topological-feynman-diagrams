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


def generators(E,duplicate):
 p0={0:1,1:0,10:11,11:10,12:13,13:12,6:7,7:6}
 p1={2:3,3:2}
 p2={8:9,9:8,10:12,12:10,11:13,13:11}
 if duplicate:
  p0.update({4:5,5:4})
  p3={4:6,6:4}
  p4={5:7,7:5}
  ps=(p0,p1,p2,p3,p4)
 else:
  p1.update({4:5,5:4})
  ps=(p0,p1,p2)
 ind={frozenset(e):j for j,e in enumerate(E)}
 return [tuple(ind[frozenset(p.get(v,v) for v in e)] for e in E) for p in ps]

def source_filter(K,E):
 return {T for T in K if len(T)!=24 and not(
  set(range(4))<=(W:={v for i in T for v in E[i]}) and 12-(len(T)-len(W)+1)>len(set(range(10,14))-W))}


for d in (False,True):
 E=graph(d);K,_=candidates(E);J=source_filter(K,E)
 G=generators(E,d)
 def loops(T):return len(T)-len({v for i in T for v in E[i]})+1
 odd={T for T in J if loops(T)%2 or len(T) not in (2*loops(T),2*loops(T)+1)}
 pool=set(J); dist=Counter()
 while pool:
  work=[min(pool)];seen=set(work)
  while work:
   T=work.pop()
   for g in G:
    U=tuple(sorted(g[i] for i in T))
    if U not in seen: work.append(U);seen.add(U)
  assert all((T in odd)==(min(seen) in odd) for T in seen)
  dist[(min(seen) in odd,len(seen))]+=1
  pool-=seen
 assert len(J-odd)==(25 if d else 26)
 assert [T for T in J-odd if len(T)>1]==([] if d else [(0,9,10,13,14)])
 print(d,len(odd), len(J)-len(odd), dict(Counter((len(T),loops(T)) for T in J-odd)),dict(sorted(dist.items())))
