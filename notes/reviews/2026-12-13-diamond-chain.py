"""Global spanning-tree and position-space controls for the two-ended diamond chain."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import prod, factorial, comb
from pathlib import Path
from random import Random
from runpy import run_path
import json
import sys

from flint import fmpq, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'explore/five-d-cs-costello/order-six/diamonds/chain'))
sys.path.insert(0, str(ROOT/'explore/circuit-general/cores'))
import chain
from odd_three_point import tetrahedron
direct = run_path(str(HERE/'2026-12-13-towers.py'))['direct']


def edges(s):
    i = 4*(s-1)
    l,r,x,y,z,h = range(i+4,i+10)
    ends = [(0,l),(l,r),(l,x),(x,y),(y,r),(r,1),(i,z),(z,h),(h,i+1)]
    boxes = [(j+a,j+b) for j in range(0,i+1,4) for a in (0,1) for b in (2,3)]
    links = [(j+a,j+a+(4 if j==i-4 else 2)) for j in range(0,i,4) for a in (2,3)]
    out = tuple(ends+boxes+links)
    assert out==chain.edges(s)
    return out


def prefactor(s):
    return Q(factorial(2*s+2),4**(s+1)*factorial(s+1))


def chart(s):
    g = edges(s)
    p = ((1,0),(-1,1),(2,3),(-2,-4))
    ts = [Q(i) for i in Random(599+s).sample(range(1,50),len(g))]
    w = ts[1]*ts[3]*ts[7]*prod(ts[j]*ts[j+3]-ts[j+1]*ts[j+2] for j in range(9,9+4*s,4))
    val,u,_ = direct(g,ts,p)
    assert val and val*u**(s+3)==prefactor(s)*(-2)**(s+1)*w**s
    return dict(U=int(u), product=int(w), signed_without_sqrt=str(val))


def mask_currents(graph,chosen,v):
    """Tree current on each directed edge as a signed subset of the first three charges."""
    adj = [[] for _ in range(v)]
    for e in chosen:
        a,b = graph[e]
        adj[a].append((b,e,-1))
        adj[b].append((a,e,1))
    order = [(v-1,-1,-1,0)]
    for i,parent,_,_ in order:
        order.extend((j,i,e,sgn) for j,e,sgn in adj[i] if j!=parent)
    assert len(order)==v
    supply = [0]*(v-4)+[1,2,4,0]
    currents = [0]*len(graph)
    for i,parent,e,sgn in reversed(order[1:]):
        currents[e] = sgn*supply[i]
        supply[parent] |= supply[i]
    assert supply[-1]==7
    return tuple(currents)


def trees(s):
    """Enumerate every spanning tree, intersecting no local transfer states."""
    g = edges(s)
    v = 4*s+6
    chosen,extra = [],[1]*len(g)
    def visit(i,label):
        if len(chosen)==v-1:
            yield tuple(extra),mask_currents(g,chosen,v)
            return
        a,b = g[i]
        if label[a]!=label[b]:
            chosen.append(i)
            extra[i] = 0
            yield from visit(i+1,[label[a] if x==label[b] else x for x in label])
            extra[i] = 1
            chosen.pop()
        if len(g)-i+len(chosen)>=v:
            yield from visit(i+1,label)
    yield from visit(0,list(range(v)))


def tree_count(s):
    g = edges(s)
    incidence = fmpz_mat([[int(i==a)-int(i==b) for a,b in g] for i in range(4*s+5)])
    return int((incidence*incidence.transpose()).det())


def ff(x):
    return fmpq(x.numerator,x.denominator)


@cache
def gamma(x):
    assert x>0 and x.denominator in (1,2)
    n = int(x)
    if n==x:
        return Q(factorial(n-1))
    return Q(factorial(2*n),4**n*factorial(n))


def simplex(row):
    return prod(map(gamma,row))/gamma(sum(row))


@cache
def centers(s,q,z):
    t = tuple(1+x+s*int(i in (1,3,7)) for i,x in enumerate(z))
    a,b = t[1],sum(t[2:5])
    left = t[0],a+b-q,t[5]
    coeff = simplex(t[2:5])*simplex((q-a,q-b))*simplex(left)*simplex(t[6:])
    return sum(left),sum(t[6:]),ff(prefactor(s)*coeff)


@cache
def beta(a,b):
    assert a>0 and a==int(a) and b>0
    return Q(factorial(int(a)-1))/prod(b+j for j in range(int(a)))


@cache
def gluing(q,x,a,b):
    # R_left=1. Integrate both links and the right scale, then
    # divide by the two endpoint completion beta factors.
    y = q-a-b-x
    value = beta(a,q-a)*beta(b,q-a-b)*beta(y,x)/(beta(q-x,x)*beta(y,q-y))
    return q-y,ff(value)


@cache
def positions(s,q,m,f,extra):
    out = [Q(0),Q(0)]
    for j in range(s+1):
        a,b,c,d = [1+u+v for u,v in zip(extra,(s-j,j,j,s-j))]
        assert m+f+a+b+c+d==3*q
        values = tetrahedron((m,a,b),(c,f,d),q)
        for k,t in enumerate(values):
            out[k] += (-1)**j*comb(s,j)*t
    return tuple(map(ff,out))


def scalar(s,extra):
    k,r = divmod(sum(extra),2*s+2)
    assert r==0
    q = s+Q(7,2)+k
    m,right,coeff = centers(s,q,extra[:9])
    polynomial = [coeff]
    for i in range(s):
        t = extra[9+4*i:13+4*i]
        x = m+4+2*s+sum(t)-2*q
        f = q-x
        if i==s-1:
            assert f==right
            a,b = positions(s,q,f,m,t)
        else:
            a,b = positions(s,q,m,f,t)
            m,scale = gluing(q,x,1+extra[9+4*s+2*i],1+extra[10+4*s+2*i])
            a,b = a*scale,b*scale
        if not a and not b:
            return (0,)*(s+1)
        polynomial = [a*u+b*v for u,v in zip(polynomial+[0],[0]+polynomial)]
    return tuple(polynomial)


def first(s):
    N = 6*s+7
    totals = [[[fmpq(0)]*(s+1) for j in range(3)] for i in range(N)]
    k,expected = chain.first(s)
    bare = scalar(s,(0,)*N)
    assert tuple(map(str,k))==tuple(map(str,bare))
    n=active=0
    for extra,current in trees(s):
        n+=1
        row = scalar(s,extra)
        if not any(row):
            continue
        active+=1
        for e,m in enumerate(current):
            if m:
                for j,dest in enumerate(totals[e]):
                    if abs(m)>>j&1:
                        for h,x in enumerate(row):
                            dest[h] += x if m>0 else -x
    assert n==tree_count(s)
    transformed = []
    for e,(a,b,c) in enumerate(totals):
        # Recover P, (p0-p1)/2, (p2-p3)/2 from p0,p1,p2.
        row = [[(x+y-z)/2 for x,y,z in zip(a,b,c)],[x-y for x,y in zip(a,b)],c]
        formatted = [list(map(str,column)) for column in row]
        assert formatted==[list(map(str,column)) for column in expected[e]],(s,e,formatted,expected[e])
        transformed.append(formatted)
    return dict(bare=list(map(str,bare)),trees=n,trees_with_nonzero_weight=active,
                first=transformed)


def pair_or_triple(s,letters):
    """Keep the contribution of each ordered choice of full trees."""
    assert 2<=len(letters)<=3
    terms = [[] for _ in letters]
    for extra,current in trees(s):
        key = sum(x<<(2*i) for i,x in enumerate(extra))
        for (e,z),store in zip(letters,terms):
            m = current[e]
            charge = sum(y for j,y in enumerate(z) if abs(m)>>j&1)
            if charge:
                store.append((key,charge if m>0 else -charge))
    coeff = {0:1}
    for local in terms:
        next_row = Counter()
        for u,x in coeff.items():
            for v,y in local:
                next_row[u+v]+=x*y
        coeff = next_row
    ans = [fmpq(0)]*(s+1)
    for code,c in coeff.items():
        if c:
            extra = tuple(code>>(2*i)&3 for i in range(6*s+7))
            for j,x in enumerate(scalar(s,extra)):
                ans[j]+=x*c
    v = list(map(str,ans))
    assert any(ans)
    assert v==list(map(str,chain.word(s,letters))),letters
    return dict(squares=s,letters=letters,trees_per_letter=list(map(len,terms)),
                shifted_terms=len(coeff),value=v)



if __name__ == '__main__':
    raw = {s:chart(s) for s in range(2,6)}
    results = {s:first(s) for s in (2,3)}
    samples = (
        (2,[(0,(1,0,0)),(1,(0,1,0))]),
        (2,[(1,(0,0,1))]*2),
        (2,[(17,(0,0,1)),(14,(0,0,1))]),
        (2,[(2,(0,0,1))]*2+[(3,(1,-1,0))]),
        (3,[(2,(0,0,1)),(6,(0,0,1))]),
    )
    words = [pair_or_triple(s,letters) for s,letters in samples]
    report = dict(signed_densities=raw,integrals=results,words=words,
                  distinct_signed_square_sums=positions.cache_info().currsize)
    print(json.dumps(report,indent=2))
