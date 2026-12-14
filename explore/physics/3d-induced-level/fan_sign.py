"""Two checks on the all-order 3d sign, using exact arithmetic."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from random import Random
import sys
import json

from flint import fmpz_mat
import networkx as nx
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'code'))
from htk.graph import Graph


def graphs():
    # All simple unrooted Laman classes in the graph atlas, with every root.
    for g in nx.graph_atlas_g():
        v = len(g)
        if v < 2 or g.number_of_edges() != 2*v-3:
            continue
        if any(g.subgraph(sub).number_of_edges() > 2*k-3
               for k in range(2, v) for sub in combinations(g, k)):
            continue
        for root in g:
            perm = [i for i in g if i != root] + [root]
            yield v-2, [(perm.index(i), perm.index(j)) for i, j in g.edges]
    for n in (6, 8, 10, 12, 14, 16):
        path = [(i,i+1) for i in range(n)]
        spokes = [(i,n+1) for i in range(n+1)]
        yield n, path+spokes
        yield n, path+[(n,0)]+spokes[1:]


def oriented():
    data = Counter()
    rng = Random(883)
    for n, edges in graphs():
        rng.shuffle(edges)
        edges = [p if rng.randrange(2) else p[::-1] for p in edges]
        m = n+1
        g = Graph(m+1, edges)
        C = g.cycle_matrix()
        B = g.incidence()
        assert len(C) == n and len(B) == 2*n+1
        coords = [[rng.randrange(-1000,1000) for _ in range(m)]+[0] for _ in range(2)]
        # After extracting prefactors, scale every dt_e column by 2*t_e.
        forms = []
        currents = [[], []]
        for e, (i,j) in enumerate(edges):
            for a in (0,1):
                row = [0]*(2*m+len(edges))
                row[a:2*m:2] = B[e]
                y = (2-a)*(coords[a][i]-coords[a][j])
                row[2*m+e] = -y
                forms.append(row)
                currents[a].append(y)
        cycles = [[x*y for x,y in zip(row,currents[a])] for a in (1,0) for row in C]
        for skip in range(len(edges)):
            h = 2*m+skip
            raw = fmpz_mat([r[:h]+r[h+1:] for r in forms]).det()
            split = fmpz_mat([r[:skip]+r[skip+1:] for r in cycles]).det() if n else 1
            assert raw and raw == (-1)**comb(m,2)*split
            data[n] += 1
    return [[n,total//(2*n+1),total,(-1)**comb(n+1,2)] for n,total in sorted(data.items())]


def symbolic():
    n = s.symbols('n', integer=True)
    m = n-2

    def M(i,j):
        right = prod(s.Integer(d+2*r)/(m+d+2*r) for r in range(j) for d in (1,2,3))
        return right*prod((2*j+3+2*r)/(m+3+2*j+2*r) for r in range(i))

    z = 6*M(0,2)/((m+7)*(m+1)*(m+2))
    w = 30*M(0,1)/((m+7)*(m+5)*(m+1)*(m+2))
    e11 = (3*M(1,1)-2*z)/(m+5)
    e20 = (3*M(2,0)-4*w)/(m+3)
    first = s.Rational(3,35)*(M(1,2)-M(2,1))-z-2*e11+e20+2*w

    def diff(d):
        return 3*d/((d+1)*(2*d+1))

    second = 2*M(1,1)*diff(n/2)-M(2,0)*diff(m/2)
    check = 72/(n*(n-1)*(n+1)**2*(n+2))
    assert s.cancel(first+second-check) == 0
    return [str(s.factor(v)) for v in (first,second,check)]


def rise(k,d):
    return prod((k+i for i in range(d)),start=F(1))


@cache
def moments(m):
    """Ordered right-to-left dividers, independent of closed formulas."""
    @cache
    def rec(i,a,b,c,d):
        if i == m:
            return sum((-1)**j*comb(c,j)*rise(F(1,2),a+d)*rise(F(m,2),b+j)
                       /rise(F(m+3,2),a+b+d+j) for j in range(c+1))
        ui = F(m+1-i,m+1-i+2*(a+d))
        return ui*sum(comb(a,j)*rise(F(3,2),a-j)*rise(F(i,2),b+j)
                      *rec(i+1,j,b,c,d)/rise(F(i+3,2),a+b) for j in range(a+1))

    @cache
    def get(a,b,c,d):
        return sum((-1)**j*comb(a,j)*rec(1,j,b,c,d) for j in range(a+1))
    return get


def parity(seq):
    return (-1)**sum(i>j for i,j in combinations(seq,2))


def signs(m):
    # Odd labels 2i,2i+1 at vertex i, then root psi. A surviving
    # root ghost in the second step is already moved behind psi.
    front = [x for i in range(2,m+1) for x in (2*i,2*i-1)]
    last = 2*m+2
    left = parity([2,0]+front+[last-1,1,last])
    right = -parity([2,1]+front+[last,0,last-1])
    pair = parity([2,0]+front+[last,1,last-1])
    assert (left,right,pair) == (1,-1,-1)
    return left,right,pair


def K(m):
    return F(2**m,(m+1)*factorial(m)**2)


def ordered(n):
    target = [1,n//2,n//2+1]
    total = [0,0]
    for k in range(2,n,2):
        l = n-k
        if min(k,l)>2:
            continue
        left,right,_ = signs(k)
        pair = signs(l)[-1]
        # First match phi or psi and emit a ghost of order g,
        # leaving differentiated matter of orders a and b.
        terms = [(k//2+i,k//2+2-i,0,left*comb(2,i)*moments(k)(i,2-i,0,0))
                 for i in range(3)] + [(k//2,2,k//2,right)]
        for g,a,b,weight in terms:
            for i in range(a+1):
                for j in range(b+1):
                    order = [g,l//2+i+j,l//2+a+b-i-j]
                    if sorted(order) != target:
                        continue
                    v = comb(a,i)*comb(b,j)*moments(l)(i,a-i,b-j,j)
                    total[int(g!=1)] -= pair*weight*parity(order)*v

    D = n*(n-1)*(n+1)**2*(n+2)*(n+3)
    assert total == [F(9*(n-2)*(5*n*n+15*n-2),D),F(-45*(n**3+n*n-8*n-4),D)]
    # Charge one, before dividing by the common factorial and two bare factors.
    positive = sum(total)*factorial(n-1)*K(2)*K(n-2)
    a = moments(n)
    classical = -2*factorial(n-1)*K(n)*(a(1,0,0,0)-a(0,1,0,0))
    assert positive == -classical > 0
    return [n,(-1)**(n//2),str(positive)]


if __name__ == '__main__':
    print(json.dumps(dict(oriented=oriented(),symbolic=symbolic(),
                          ordered=[ordered(n) for n in range(4,42,2)]),indent=2))
