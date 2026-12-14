"""Separate radial phases and build the projective volume requests."""
from collections import Counter
from math import gcd
from angular import connected, det, kernels, representatives


def positive(data):
    if not data:
        return {}
    n=len(next(iter(data)))
    res=Counter()

    def rec(mix,c):
        x=next((x for x in mix if x[-1]==-1),None)
        y=next((y for y in mix if y[-1]==1),None)
        assert x or y
        if not (x and y):
            if x:
                mix=[r[:-1]+(-r[-1],) for r in mix]
                c*=(-1)**n
            res[tuple(sorted(mix))]+=c
            return
        rest=list(mix)
        rest.remove(x)
        rest.remove(y)
        z=tuple(a+b for a,b in zip(x,y))
        g=gcd(*z)
        assert c%g==0
        rest.append(tuple(t//g for t in z))
        rec(rest+[x],c//g)
        rec(rest+[y],c//g)

    for r,c in data.items():
        rec(r,c)
    return {r:c for r,c in res.items() if c}


def encode(g):
    return ''.join(str(u) for p in g for u in p)


def candidates(n):
    return [g for g,a,f in representatives(n)
            if f and connected(g) and set(u for w in g for u in w)>={0,1}]


def requests(g):
    n=len(g)
    sums=Counter()
    for factors,c in positive(kernels(g)).items():
        rows=factors+((0,)*n+(1,),) if n%2==0 else tuple(r[:-1] for r in factors)
        m=tuple(sorted(rows))
        a=det(m)
        assert a and c%a==0
        sums[m]+=c//a
    return {m:c for m,c in sums.items() if c}


def serialize(graphs,stream):
    print(len(graphs),file=stream)
    for g in graphs:
        coeff=requests(g)
        print(len(g),encode(g),len(coeff),file=stream)
        for m,c in sorted(coeff.items()):
            assert max(max(r) for r in m)<=9
            print(c,encode(m),file=stream)
    stream.flush()


if __name__=='__main__':
    import sys
    serialize([g for n in range(1,5) for g in candidates(n)],sys.stdout)
