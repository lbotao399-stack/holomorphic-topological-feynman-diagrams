"""The complete first box and lowest binomial orders on a five-exchange-order path."""
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
import json

from chamber import Graph,orders


def orthotope_moments(graph):
    # Pack heat exponents as digits. Each exponent <= h before multiplying prod t.
    base = graph.h+1
    polys = [tuple((sum(e*base**i for i,e in enumerate(key)),value) for key,value in f.items())
             for f in graph.M]
    def integral(r):
        return (1-Q(1,2**(r+2)))/(r+2)
    D = lcm(*(integral(i).denominator for i in range(base)))
    values = [int(D*integral(i)) for i in range(base)]

    @cache
    def all_pivots(code):
        a,b = 1,0
        for _ in range(graph.E):
            code,n = divmod(code,base)
            b,a = b*values[n]+a,a*values[n]
        assert code==0
        return b

    @cache
    def moments(bars):
        poly = {0:1}
        for i in sorted(bars,key=lambda j:len(polys[j])):
            out = defaultdict(int)
            for k,v in poly.items():
                for key,w in polys[i]:
                    out[key+k] += v*w
            poly = {k:v for k,v in out.items() if v}
        return sum(v*all_pivots(key) for key,v in poly.items())

    return D**(graph.E-1),moments


def gap_moments(graph,axis):
    D = 7
    wanted = set(tuple(i for i,j in enumerate(axes) if j==axis) for _,axes in graph.wedge)
    line = list(range(graph.m) if axis==0 else range(graph.m,graph.l))
    sums = {key:defaultdict(lambda:[0,0]) for key in wanted}
    count = 0
    for order in orders(line,graph.bulk):
        count += 1
        where = {v:i for i,v in enumerate(order)}
        pairs = [(where.get(i,where[-1]),where.get(j,where[-1])) for i,j in graph.edges]
        intervals = [(min(i,j),max(i,j)) for i,j in pairs]
        lengths = [i-j for i,j in pairs]
        H = sum(j*j for j in lengths)
        for p,q in wanted:
            i,j = intervals[p]
            k,l = intervals[q]
            overlap = max(0,min(j,l)-max(i,k))
            uv = lengths[p]*lengths[q]
            dot = -overlap if uv<0 else overlap
            z = sums[p,q][H]
            z[0] += 27*uv+dot
            z[1] += (72+27*(D-2))*uv+(48+28*(D-1)-72-27*(D-2))*dot
    assert count==6720
    return sums


def replay():
    g = Graph((0,1,2),(3,4,5),((0,3,6),(1,6,7),(4,7,8),(2,5,8)))
    assert (g.h,g.E,g.D,g.sign)==(5,9,14,-1)
    denom,moments = orthotope_moments(g)
    left,right = gap_moments(g,0),gap_moments(g,1)
    total = defaultdict(int)
    for sign,axes in g.wedge:
        x,y,bars = [tuple(i for i,j in enumerate(axes) if j==k) for k in range(3)]
        coeff = sign*moments(bars)
        for h,(X,Y) in left[x].items():
            for k,(A,B) in right[y].items():
                total[h+k] += coeff*(X*B+Y*A)
    exact = sum(Q(v,k**g.E) for k,v in total.items())
    exact *= Q(g.scale,denom*48**2*2**13*len(g.U)*len(g.T)**g.h)
    assert exact
    return dict(kind="first dyadic box, binomial orders (0,0,0) only",
                removed="(2*pi)^(-9) z^(-5)",angle="pi/2",
                chambers_per_axis=6720,charts=6720**2*g.D*g.E,
                spectral_terms=[len(g.U),len(g.T)],exterior_terms=len(g.wedge),
                energy_levels=len(total),floor_times_10_to_40=exact*10**40//1,
                value=str(exact),sha256=sha256(str(exact).encode()).hexdigest())


if __name__=="__main__":
    print(json.dumps(replay(),indent=2))
