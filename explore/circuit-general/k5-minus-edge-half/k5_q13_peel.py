
"""Sparse exact singleton peeling for q=13/2 K5 rows."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import gcd
import sys
import k5_q7 as base
from k5_orderly_enum import representatives
from k5_q13_span_rank import direct_context

q=F(13,2)
base.q=q
base.stars.cache_clear()


def all_rows(domain):
    pos={e:j for j,e in enumerate(base.K5)}
    @lru_cache(maxsize=65536)
    def can(a):
        return base.orbit(a)
    where={a:i for i,a in enumerate(domain)}
    order=[]
    for v,j in permutations(range(5),2):
        d=pos[tuple(sorted((v,j)))]
        ops=tuple((pos[tuple(sorted((v,k)))],pos[tuple(sorted((j,k)))])
                  for k in range(5) if k not in (v,j))
        order.append((d,ops))
    for i,a in enumerate(domain):
        for d,ops in order:
            if a[d]>=int(q) or any(a[r]<=1 or a[t]>=int(q) for r,t in ops):
                continue
            out=Counter({i:int(2*(-3*q+2*a[d]+sum(a[r] for r,_ in ops)))})
            for r,t in ops:
                for z,sign in ((d,-1),(t,1)):
                    b=list(a);b[r]-=1;b[z]+=1
                    k=where.get(can(tuple(b)))
                    if k is None:break
                    out[k]+=int(sign*2*(q-a[z]-1))
                else:continue
                break
            else:
                out={k:v for k,v in out.items() if v}
                if out:
                    g=gcd(*out.values())
                    yield tuple(sorted((k,v//g) for k,v in out.items()))


def main(export=False):
    domain=sorted(dict(representatives(q)))
    assert len(domain)==17979
    direct={i for i,a in enumerate(domain) if direct_context(a,q,1)}
    assert len(direct)==9898
    rows=sorted(set(all_rows(domain)))
    print("distinct complete position rows",len(rows),file=sys.stderr)
    unknown=[set(i for i,c in row if i not in direct) for row in rows]
    at=defaultdict(list)
    for r,S0 in enumerate(unknown):
        for i in S0:at[i].append(r)
    ready=deque(r for r,S0 in enumerate(unknown) if len(S0)==1)
    print("initial singleton rows",len(ready),file=sys.stderr)
    solved={}
    @lru_cache(maxsize=None)
    def value(i):
        if i in solved:return solved[i]
        assert i in direct
        out=base.direct(domain[i])
        assert out is not None
        return out[1]
    trace={}
    while ready:
        r=ready.popleft()
        if len(unknown[r])!=1:continue
        i=next(iter(unknown[r]))
        known=[(value(k),c) for k,c in rows[r] if k!=i]
        assert known
        own=next(c for k,c in rows[r] if k==i)
        solved[i]=tuple(-sum(c*v[j] for v,c in known)/own for j in range(2))
        trace[i]=r
        for n in at[i]:
            unknown[n].remove(i)
            if len(unknown[n])==1:ready.append(n)
    assert len(solved)==3847
    print("peeled non-direct",len(solved),"direct rows evaluated lazily",value.cache_info().currsize,
          "unresolved",len(domain)-len(direct)-len(solved),file=sys.stderr)
    checks=[r for r,row in enumerate(rows) if not unknown[r] and any(i in solved for i,_ in row)]
    assert len(checks)==32587
    assert all(sum(c*value(i)[j] for i,c in rows[r])==0 for r in checks for j in range(2))
    print("exact post-peel position checks",len(checks),file=sys.stderr)
    def atan(x):
        z=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
        return z,z+x**41/41
    a,b=atan(F(1,5));c,d=atan(F(1,239))
    lo,hi=(16*a-4*d)**2,(16*b-4*c)**2
    assert all(x+lo*y>0 and x+hi*y>0 for x,y in solved.values())
    a=(1,2,3,6,4,6,6,4,1,6)
    k=domain.index(a)
    assert k in solved and solved[k]==(F(78607,6488064000),-F(177729,236223201280))
    print("all positivity checks certified; singleton reached:",k in solved,file=sys.stderr)
    if export:
        print("orbit\tpi5\tpi7\tpivot_row")
        for i,r in sorted(trace.items()):
            print("".join(map(str,domain[i])),*map(str,solved[i]),r,sep="\t")
    return domain,solved,rows,unknown,trace


if __name__=="__main__":
    main("--tsv" in sys.argv)
