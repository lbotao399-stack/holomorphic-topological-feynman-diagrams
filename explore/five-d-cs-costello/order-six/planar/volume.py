"""Antipodal planar current volumes from cyclic orders and strong Dirichlet bounds."""
from fractions import Fraction as Q
from itertools import permutations
from functools import cache
from math import factorial
from phase import embeddings,load
from detector import GRAPHS,P,assignments
import json


def dual(i,w):
    ch=GRAPHS[i]['chains']
    core=tuple((s[0],s[-1]) for s in ch)
    marked={j for j,s in enumerate(ch) if len(s)>2}
    for mask,exterior in embeddings(core):
        blocks=[f for m,f in embeddings(core) if m==mask and f!=exterior]
        assert len(blocks)==6
        if not marked.issubset({h//2 for h in exterior}):
            continue
        face={h:j for j,f in enumerate(blocks) for h in f}
        neighbors=[sum({1<<face[h^1] for h in f if h^1 in face}) for f in blocks]
        pts=[]
        x=y=0
        for h in exterior:
            path=ch[h//2]
            if h&1:
                path=path[::-1]
            pts.append((face[h^1],x,y))
            for v in path[1:-1]:
                a,b=P[w[v-10]]
                x,y=x+a,y+b
                pts.append((face[h^1],x,y))
        assert len(pts)==19-sum(len({h//2 for h in f if h^1 in face}) for f in blocks)//2
        assert x==y==0
        distinct={(x,y) for _,x,y in pts}
        if len(distinct)!=3:
            continue
        bd=[sum({1<<j for j,x,y in pts if (x,y)==p}) for p in sorted(distinct)]
        assert all(bd)
        return tuple(neighbors),tuple(bd)
    raise ValueError((i,w))


@cache
def admissible(adj,low,high):
    # Permutation of the six interior values in increasing order.
    cases=[]
    for p in permutations(range(6)):
        seen=0
        for j in p:
            if not (low>>j&1 or adj[j]&seen):
                break
            seen|=1<<j
            if not (high>>j&1 or adj[j]&~seen):
                break
        else:
            cases.append(p)
    return tuple(cases)


def polar_volume(adj,a,b,c):
    # x+y and x/(x+y) are independent for the uniform triangle.
    return Q(len(admissible(adj,a,b|c))*len(admissible(adj,c,b)),2**6*factorial(6)**2)


def estimate(i,w):
    adj,bd=dual(i,w)
    return min(polar_volume(adj,a,b,c) for a,b,c in permutations(bd))


if __name__=='__main__':
    records=[]
    d=load('planar/detector.json')
    cases=d['residual']+[[383,w,str(c)] for w,c in assignments(383)]
    for i,w,c in cases:
        v=estimate(i,w)
        records.append([i,list(w),c,str(v)])
    total=sum(abs(Q(c))*Q(v) for _,_,c,v in records)
    constants=list(map(Q,d['finite']))
    def atan(k,n):
        return sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n))
    lo,hi=[16*atan(5,n)-4*atan(239,n+1) for n in (12,13)]
    a,b,c=constants
    assert b<0 and c<0 and 3<lo<hi<4
    f=lambda t:a+b*t*t+c*t**4
    assert -114<Q(10**6)*f(hi)<Q(10**6)*f(lo)<-113
    assert -Q(38,1000)<f(hi)-total<f(lo)+total<Q(38,1000)
    print(json.dumps(dict(bound=str(total),rows=records),indent=2))
