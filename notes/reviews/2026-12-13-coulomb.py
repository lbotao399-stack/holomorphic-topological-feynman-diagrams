"""Check the Coulomb moments against angular walks and the full edge archive."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import prod,comb
from pathlib import Path
import json
import sys

from flint import fmpq as Q

ROOT=Path(__file__).resolve().parents[2]
DIR=ROOT/"explore/physics/3d-induced-level"
sys.path.insert(0,str(DIR/"tadpole-moments"))
from moments import normalized

F=Q(1,2)
# Coefficients in increasing powers of the ordered point, beta variable and r.
factor=[(2,0,0,1),(0,0,2,1),(1,0,2,-2),(2,0,2,1),
        (1,0,1,2),(2,0,1,-2),(1,1,1,-4),(2,1,1,4)]


def rise(x,n):
    return prod((x+i for i in range(n)),start=Q(1))


@cache
def polynomial(ds):
    # Nested integration of the sorted uniform points, normalizing at every stage.
    v={(0,0,0):Q(1)}
    n=len(ds)
    for i,d in enumerate(ds,1):
        for step in range(d):
            u=Counter()
            for (x,y,r),c in v.items():
                for a,b,l,t in factor:
                    u[x+a,y+b,r+l]+=c*t
            v=u
        v={k:c*i/(i+k[0]) for k,c in v.items() if c}
    out=Counter()
    for (_,y,r),c in v.items():
        out[r]+=c*rise(F*(n-1),y)/rise(n,y)
    return out


@cache
def integrate(ds,k):
    # j_*^k times the ordinary spoke powers ds.
    n=len(ds)
    c=2*prod(rise(3*F,d) for d in ds)/((k+1)*rise(n+F,sum(ds)+k))
    return c*sum(y*(rise((n+r)*F,k+1)-rise((n+r-1)*F,k+1))
                 for r,y in polynomial(ds).items())


def test(n,bound):
    tests=0
    for d in range(bound+1):
        for marks in combinations_with_replacement(range(n),d):
            ds=tuple(marks.count(i) for i in range(n))
            assert normalized(ds)==integrate(ds,0),(ds,normalized(ds),integrate(ds,0))
            for k in (1,2,3):
                diff=sum((-1)**j*comb(k,j)*integrate(ds[::-1],j) for j in range(k+1))
                assert integrate(ds,k)==diff
            tests+=1
    return n,bound,tests


def archive():
    tab=json.loads((ROOT/"explore/taxonomy/higher-order-completion/tadpole_all_edges.json").read_text())
    for row in tab["moments"]:
        # Each linear form in 1, j_*, j_1,...,j_4 from Kirchhoff conservation.
        out={((0,0,0,0),0):Q(1)}
        for i in row["edges"]:
            a,b=tab["edges"][i]
            if b==5:
                coeff=[0,0]+[int(j==a) for j in range(1,5)]
            elif (a,b)==(0,4):
                coeff=[1,-1,0,0,0,0]
            else:
                assert b==a+1
                coeff=[0,1]+[-int(j<=a) for j in range(1,5)]
            v=Counter()
            for (ds,k),c in out.items():
                for t,l in enumerate(coeff):
                    if l:
                        d=tuple(u+int(t==j) for j,u in enumerate(ds,2))
                        v[d,k+int(t==1)]+=l*c
            out=v
        result=sum(c*integrate(ds,k) for (ds,k),c in out.items())/630
        assert result==Q(row["value"].get("sqrtpi^4",0)),(row,result)
    return len(tab["moments"])


if __name__=="__main__":
    cases=[test(n,d) for n,d in ((2,8),(4,5),(6,4),(8,3),(10,2),(16,2))]
    print(json.dumps(dict(archive=archive(),angular=cases),indent=2))
