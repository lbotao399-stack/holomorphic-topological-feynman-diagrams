
"""Exact q13 K5 affine-cycle waves after singleton peeling."""
from collections import defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import sys

import k5_q7 as base
from k5_orderly_enum import representatives
from k5_q13_peel import all_rows, q
from k5_q13_span_rank import direct_context

# All these caches are local to the fixed pole q.
base.moment_density=lru_cache(maxsize=4096)(base.moment_density)
base.monomials=lru_cache(maxsize=4096)(base.monomials)


def main(export=False,return_state=False):
    domain=sorted(dict(representatives(q)))
    assert len(domain)==17979
    direct={i for i,a in enumerate(domain) if direct_context(a,q,1)}
    assert len(direct)==9898
    rows=sorted(set(all_rows(domain)))
    assert len(rows)==103013
    unknown=[{i for i,c in row if i not in direct} for row in rows]
    at=defaultdict(list)
    for r,S0 in enumerate(unknown):
        for i in S0:at[i].append(r)
    ready=deque(r for r,S0 in enumerate(unknown) if len(S0)==1)
    print("initial singleton rows",len(ready),file=sys.stderr,flush=True)
    solved={}
    affine_only={}

    @lru_cache(maxsize=None)
    def direct_value(i):
        a=base.direct(domain[i])
        assert a is not None
        return a[1]

    def val(i):
        if i in solved:return solved[i]
        assert i in direct
        return direct_value(i)

    def mark(i,new):
        assert i not in solved and i not in direct
        solved[i]=new
        for r in at[i]:
            unknown[r].remove(i)
            if len(unknown[r])==1:ready.append(r)

    def rhs(r):
        known=[(val(i),c) for i,c in rows[r] if i not in unknown[r]]
        return tuple(-sum((c*x[k] for x,c in known),F(0)) for k in range(2))

    def singleton():
        n=0
        while ready:
            r=ready.popleft()
            if len(unknown[r])!=1:continue
            i=next(iter(unknown[r]))
            a=next(c for j,c in rows[r] if i==j)
            mark(i,tuple(x/a for x in rhs(r)));n+=1
        return n

    def full_components():
        p=1009
        adj=defaultdict(list)
        for r,row in enumerate(rows):
            if len(unknown[r])!=2:continue
            (i,a),(j,b)=((i,c) for i,c in row if i in unknown[r])
            if a%p and b%p:
                adj[i].append((j,r,a,b))
                adj[j].append((i,r,b,a))
        seen={}
        hit=[]
        for root in sorted(adj):
            if root in seen:continue
            seen[root]=1
            Q=deque([root]);comp=set();full=False
            while Q:
                i=Q.popleft();comp.add(i)
                for j,r,a,b in adj[i]:
                    v=seen[i]*(-a*pow(b,-1,p))%p
                    if j in seen:
                        if seen[j]!=v:full=True
                    else:
                        seen[j]=v;Q.append(j)
            if full:hit.append(comp)
        return adj,hit

    def affine_solve(adj,comp):
        @lru_cache(None)
        def residual(r):return rhs(r)
        root=min(comp)
        A={root:(F(1),(F(0),F(0)))}
        Q=deque([root])
        master=None
        used=set()
        while Q:
            i=Q.popleft()
            slope,offset=A[i]
            for j,r,a,b in adj[i]:
                used.add(r)
                v=F(-a,b)*slope
                h=residual(r)
                y=tuple((h[k]-a*offset[k])/b for k in range(2))
                if j not in A:
                    A[j]=(v,y);Q.append(j)
                else:
                    u,z=A[j]
                    if u==v:assert z==y
                    else:
                        candidate=tuple((y[k]-z[k])/(u-v) for k in range(2))
                        if master is None:master=candidate
                        else:assert candidate==master
        assert set(A)==comp and master is not None
        result={i:tuple(u*master[k]+v[k] for k in range(2)) for i,(u,v) in A.items()}
        assert all(sum(c*result[i][k] for i,c in rows[r] if i in unknown[r])==residual(r)[k]
                   for r in used for k in range(2))
        return result,len(used)

    assert singleton()==3847
    print("exact singleton phase",len(solved),file=sys.stderr,flush=True)
    for wave,expected in enumerate(((39,44),(44,),(21,)),1):
        adj,hit=full_components()
        assert tuple(sorted(map(len,hit)))==expected
        for component,comp in enumerate(hit,1):
            result,count=affine_solve(adj,comp)
            for i in sorted(result):
                mark(i,result[i])
                affine_only[i]=(wave,component)
            print("affine block",wave,component,len(comp),"cycle checks",count,
                  file=sys.stderr,flush=True)
        assert singleton()==0
    assert not full_components()[1]
    assert len(affine_only)==148 and len(solved)==3995
    checks=[r for r,row in enumerate(rows) if not unknown[r] and any(i in solved for i,c in row)]
    extra=[r for r in checks if any(i in affine_only for i,c in rows[r])]
    assert all(sum(c*val(i)[j] for i,c in rows[r])==0 for r in checks for j in range(2))

    def atan(x):
        z=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
        return z,z+x**41/41
    a,b=atan(F(1,5));c,d=atan(F(1,239))
    lo,hi=(16*a-4*d)**2,(16*b-4*c)**2
    assert all(x+lo*y>0 and x+hi*y>0 for x,y in solved.values())
    one=domain.index((1,2,3,6,4,6,6,4,1,6))
    assert solved[one]==(F(78607,6488064000),-F(177729,236223201280))
    print("rationally reconstructed",len(solved),"residual",len(domain)-len(direct)-len(solved),
          "exact checks",len(checks),"affine-touching",len(extra),file=sys.stderr,flush=True)
    print("all reconstructed rows strictly Machin-positive",file=sys.stderr,flush=True)
    lines=[]
    for i in sorted(affine_only):
        a,b=solved[i]
        wave,component=affine_only[i]
        lines.append("\t".join(map(str,("".join(map(str,domain[i])),a,b,wave,component))))
    text="\n".join(lines)+"\n"
    print("affine coefficient SHA256",sha256(text.encode()).hexdigest(),file=sys.stderr,flush=True)
    if export:print("orbit\tpi5\tpi7\twave\tcomponent\n"+text,end="")
    if return_state:return domain,rows,unknown,direct,solved,val


if __name__=="__main__":
    main("--tsv" in sys.argv)
