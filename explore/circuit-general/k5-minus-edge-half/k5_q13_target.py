"""On-demand q13 coefficients by exact local IBP dependency tracing."""
from collections import Counter, defaultdict, deque
from functools import lru_cache
import sys

import k5_q7 as base
from k5_orderly_enum import representatives
from k5_q13_peel import all_rows, q
from k5_q13_span_rank import direct_context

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
    trace={}
    depth={}
    while ready:
        r=ready.popleft()
        if len(unknown[r])!=1:continue
        i=next(iter(unknown[r]))
        depth[i]=1+max(depth.get(k,0) for k,c in rows[r] if k!=i)
        trace[i]=r
        for n in at[i]:
            unknown[n].remove(i)
            if len(unknown[n])==1:ready.append(n)

    assert len(trace)==3847
    print("depth histogram",sorted(Counter(depth.values()).items()),flush=True)
    if len(sys.argv)>1:
        targets=[domain.index(tuple(map(int,x))) for x in sys.argv[1:]]
        assert all(i in trace for i in targets)
    else:
        targets=[max(depth,key=lambda i:depth[i]), domain.index((1,2,3,6,4,6,6,4,1,6)),
                 min(depth,key=lambda i:depth[i])]
    @lru_cache(None)
    def value(i):
        if i in direct:
            return base.direct(domain[i])[1]
        r=trace[i]
        own=next(c for k,c in rows[r] if k==i)
        vals=[(value(k),c) for k,c in rows[r] if k!=i]
        return tuple(-sum(c*x[j] for x,c in vals)/own for j in range(2))
    for i in targets:
        r=trace[i]
        ans=value(i)
        # Check the same target against a different closed equation if one exists.
        alternative=next((k for k in at[i] if k!=r and not unknown[k]), None)
        if alternative is not None:
            assert all(sum(c*value(k)[j] for k,c in rows[alternative])==0 for j in range(2))
        print("target","".join(map(str,domain[i])),"depth",depth[i],"value",ans,
              "different closed row",alternative,flush=True)
    print("exact values evaluated over all targets",value.cache_info().currsize,flush=True)

if __name__=="__main__":
    main()
