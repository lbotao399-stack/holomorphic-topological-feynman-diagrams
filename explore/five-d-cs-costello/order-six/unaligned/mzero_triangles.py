"""Second evaluation of the separated X,Y stars, without reflections."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys

import mzero as m

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"circuit-general/cores"))
import odd_three_point as tri
from halfq import gamma


def direct(p, infinity=None):
    assert p[14]==0 and m.strict(p)
    entry=lambda i,j:p[m.IDX[i,j]]
    if infinity is None:
        infinity=min(range(4),key=lambda i:entry(i,5))
    a,b,c=[i for i in range(4) if i!=infinity]
    q=F(13,2)
    poly={(-entry(a,c),-entry(b,c),0):F(1)}
    factor=gamma(q)[0]
    for t in (4,5):
        beta=tuple(F(entry(t,i),2) for i in (a,b,c))
        factor/=prod(gamma(x)[0] for x in beta)
        poly=tri._multiply(poly,tri._unit_star(beta,q))
    result=[F(0),F(0),F(0)]
    for (u,v,s),coeff in poly.items():
        for j,r in enumerate(tri._with_measure(u,v,s,q)):
            result[j]+=r*coeff*factor
    return tuple(result)


def run():
    import hashlib
    import json
    import ibp
    from collections import Counter
    leaves,_=ibp.audit()
    results={}
    assert m.EDGES==ibp.EDGES
    for name in ("m0","d0"):
        series=[]
        ntests=0
        hist=Counter()
        rep=Counter()
        for p in sorted(leaves[name]):
            rim,hub,_,steps=m.wheel(p)
            val=m.period(p)
            assert val[2]==0
            if name=="m0":
                for j in range(4):
                    if all(p[m.IDX[i,5]]>0 for i in range(4) if i!=j):
                        assert val==direct(p,j)
                        ntests+=1
            hist[str(steps)]+=1
            rep["".join(str(x%2) for x in hub)]+=1
            series.append([p,list(map(str,val[:2]))])
        # Machin's identity with alternating remainders.
        def atan(k,n):
            return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n))
        lo=(16*atan(5,40)-4*atan(239,41))**2
        hi=(16*atan(5,41)-4*atan(239,40))**2
        assert all(F(row[1][0])+F(row[1][1])*u>0
                   for row in series for u in (lo,hi))
        minor=lambda v: F(v[1][0])*F(series[0][1][1])-F(v[1][1])*F(series[0][1][0])
        test=next(row for row in series if minor(row))
        raw=json.dumps(series,separators=(",",":")).encode("ascii")
        results[name]=dict(count=len(series),reflections=hist,spoke_parities=rep,
                           triangle_checks=ntests,first=series[0],second=test,
                           determinant=str(minor(test)),sha256=hashlib.sha256(raw).hexdigest())
    print(json.dumps(results,indent=2,sort_keys=True))


if __name__=="__main__":
    run()
