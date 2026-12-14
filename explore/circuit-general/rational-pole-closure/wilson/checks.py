"""Angular period reduction. Exact homogeneity and moment checks."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, comb, prod
from pathlib import Path
from random import Random
import json
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'line-defects/4d-cs-crossing/chambers'))
from chamber import Graph, evaluate, merge, multiply


def degree(graph, poly, t_degree, g_degree):
    assert all(sum(x[:graph.E]) == t_degree and sum(x[graph.E:]) == g_degree for x in poly)


def support(graph,u,t,h):
    """The affine direction space of the product is the sum of the three spaces."""
    rows = []
    for poly in (u,t,h):
        a = next(iter(poly))
        rows.extend(tuple(x-y for x,y in zip(b,a)) for b in poly)
    assert fmpz_mat(rows).rank() == graph.E+graph.D-2


def order_check(graph,orders):
    e,v,d,h = graph.E,graph.v,graph.D,graph.h
    assert not graph.zero
    j = sum(graph.jets)
    p = tuple(1+(13*i)%17 for i in range(e+d))
    c = Q(-5,13)
    count = 0
    for a,b in orders:
        u,t = graph.U,graph.T
        rows = graph.gap_forms(a,b)
        h0 = merge(*[(1,multiply(w,q,q)) for w,row in zip(graph.times,rows) for q in row])
        h1 = merge(*[(2*c,multiply(w,p,q)) for w,(p,q) in zip(graph.times,rows)])
        assert all(len(axes) == e and axes.count(2) == h for _,axes in graph.wedge)
        for m in graph.M:
            degree(graph,m,v,0)
        for pair in rows:
            for poly in pair:
                degree(graph,poly,0,1)
        assert sum(n+1 for n in graph.j) == e+j
        for poly,k,l in ((u,v,0),(t,v+1,0),(h0,1,2),(h1,1,2)):
            degree(graph,poly,k,l)
        support(graph,u,t,h0)
        # Every cross term lies halfway between two nonzero diagonal monomials.
        for key in h1:
            i,k = [a for a in range(e,e+d) for _ in range(key[a])]
            for x,y in ((i,k),(k,i)):
                other = list(key)
                other[x] += 1
                other[y] -= 1
                assert tuple(other) in h0
        def raw(x):
            letters = [[evaluate(q,x) for q in (*pair,m)] for pair,m in zip(rows,graph.M)]
            wedge = sum(s*prod(row[i] for row,i in zip(letters,axes)) for s,axes in graph.wedge)
            num = wedge * prod(x[i]**(k+1)*letters[i][2]**k for i,k in enumerate(graph.j))
            return Q(num,evaluate(u,x)*evaluate(t,x)**(h+j)
                     *(evaluate(h0,x)+evaluate(h1,x))**e)
        first = raw(p)
        assert first == raw(tuple(2*x for x in p[:e])+tuple(3*x for x in p[e:]))*2**e*3**d
        heat = tuple(Q(x,p[0]) for x in p[:e])
        gaps = tuple(Q(x,p[e]) for x in p[e:])
        assert raw(heat+gaps) == first*p[0]**e*p[e]**d
        count += 1
    return count


def sample(graph,rng):
    def axis(line):
        other = [-1]+graph.bulk
        rng.shuffle(other)
        for t in line:
            start = 0 if t == min(line) else other.index(t-1)+1
            other.insert(rng.randint(start,len(other)),t)
        return tuple(other)
    return [(axis(range(graph.m)),axis(range(graph.m,graph.l))) for _ in range(12)]


def chambers():
    rng = Random(3324)
    n = 0
    for p in permutations(range(4)):
        g = Graph(range(4),p,[],jets=(2,0,3,0,1,0,0,0))
        n += order_check(g,g.ordering_pairs())
    assert n == 24*25
    five = Graph(range(5),(2,4,3,0,1),[],jets=(0,2,0,0,0,0,0,1,0,0))
    extra = order_check(five,five.ordering_pairs())
    cases = [
        Graph((0,1),(2,3),((0,2,4),(1,3,4)),jets=(1,0,0,1)),
        Graph((0,1,2),(3,4),((0,3,5),(1,5,6),(2,4,6))),
        Graph((0,2),(1,3),tuple((i,(i-1)%4+4,4+i) for i in range(4))),
        Graph((0,1,2),(3,4,5),((0,3,6),(1,6,7),(4,7,8),(2,5,8)))
    ]
    tests = []
    for g in cases:
        m = g.E+g.D-2
        bound = comb(m,g.E-1)*(2*g.v+2)**(g.E-1)*2**(g.D-1)
        tests.append(dict(graph=[g.first,g.second,g.triples],dimension=m,
                          checked=order_check(g,sample(g,rng)),bound_per_order_pair=bound))
    assert all(row['checked'] == 12 for row in tests)
    return dict(four=n,five=extra,connected=tests)


def beta_half(a,q):
    """Integral of u^(a-1)/(1+u^2)^q in coefficient order 1,pi."""
    def gamma(n):
        if n % 2:
            return Q(factorial(n-1),4**(n//2)*factorial(n//2))
        return Q(factorial(n//2-1))
    value = gamma(a)*gamma(2*q-a)/(2*factorial(q-1))
    return [value if (a-j)%2 == 0 else Q(0) for j in range(2)]


def add(*terms):
    return tuple(sum(c*v for c,v in zip((t[0] for t in terms),row))
                 for row in zip(*(t[1] for t in terms)))


def single(c,n):
    """All positive-quadrant moments in basis 1, arccos(c)/sqrt(1-c*c)."""
    start = (Q(0),Q(1))
    r = {(1,1): start}
    r[2,2] = (1/(2*(1-c*c)),-c/(2*(1-c*c)))
    r[2,1] = r[2,3] = add((Q(1,2),start),(-c,r[2,2]))
    for q in range(3,n+1):
        for a in range(1,2*q-3):
            r[q,a+1] = add(((1-Q(a+1,2*q-2))/(1-c*c), r[q-1,a+1]),
                             (-c*Q(a,2*q-2)/(1-c*c), r[q-1,a]))
        r[q,1] = r[q,2*q-1] = add((1-Q(1,2*q-2),r[q-1,1]),(-c,r[q,2]))
        r[q,2*q-2] = r[q,2]
    return r


def moments():
    records = []
    for c in [Q(0),Q(3,5),Q(-12,13)]:
        r = single(c,24)
        n = 0
        for (q,a),v in r.items():
            assert v == r[q,2*q-a]
            if not c:
                assert [v[0], v[1]/2] == beta_half(a,q)
            if q > 1 and a < 2*q-2:
                assert r[q-1,a] == add((1,v),(2*c,r[q,a+1]),(1,r[q,a+2]))
                assert add((Q(a,2*q-2),r[q-1,a])) == add((c,r[q,a+1]),(1,r[q,a+2]))
                n += 2
        records.append(dict(c=str(c),moments=len(r),rows=n,last=list(map(str,r[24,24]))))
    return records


if __name__ == '__main__':
    print(json.dumps(dict(moments=moments(),chambers=chambers()),indent=2))
