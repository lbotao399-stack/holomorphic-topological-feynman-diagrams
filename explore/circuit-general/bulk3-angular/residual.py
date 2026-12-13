"""Three-arm elimination and compatibility checks for the remaining scalar routes."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json

from flint import fmpz_mpoly_ctx
import networkx as nx

from routes import ROWS, SKEL, build, trees

CTX = fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(12)))
X = CTX.gens()
ORDERS = {'V8_2': tuple(range(12)), 'V8_3': (0,1,2,3,5,6,9,8,4,7,10,11)}


def kirchhoff(core):
    return CTX.from_dict({tuple(int(i not in t) for i in range(12)):1 for t in trees(SKEL[core])})


def arms(U,edges,v):
    i,j,k = [r for r,e in enumerate(edges) if v in e]
    x,y,z = (X[r] for r in (i,j,k))
    A = U.derivative(i).derivative(j)
    rest = U - A*(x*y+y*z+z*x)
    B,C,D = [rest.derivative(r) for r in (i,j,k)]
    a,b,c = (C+D-B)//2,(D+B-C)//2,(B+C-D)//2
    assert all(p and set(map(int,p.coeffs()))=={1} for p in (A,a,b,c))
    assert all(not p.derivative(s) for p in (A,a,b,c) for s in (i,j,k))
    xx,yy,zz = x*A+a,y*A+b,z*A+c
    assert A*U==xx*yy+yy*zz+zz*xx
    return dict(center=v,indices=[i,j,k],tree_terms=len(A),arm_terms=list(map(len,(a,b,c))))


def reduce_graph(polys,pairs,j):
    """Panzer, Definition 3.6.12. Monomials implicit by Remark 3.6.13."""
    assert all(p.degrees()[j]<=1 for p in polys)
    linear = [p.derivative(j) for p in polys]
    constant = [p-d*X[j] for p,d in zip(polys,linear,strict=True)]
    out, ids, events, links = [],{},{},set()

    def factors(i,k,value):
        indices = set()
        if value:
            for p,_ in value.factor()[1]:
                if len(p)<=1:
                    continue
                name = str(p)
                if name not in ids:
                    ids[name] = len(out)
                    out.append(p)
                indices.add(ids[name])
        events[i,k] = indices

    events[-2,-1] = set()
    for i in range(len(polys)):
        factors(-2,i,constant[i])
        factors(-1,i,linear[i] or constant[i])
    for i,k in sorted(pairs):
        factors(i,k,linear[i]*constant[k]-linear[k]*constant[i])
    for i,h in events:
        for k in range(h+1,len(polys)):
            if (h,k) in events and (i,k) in events:
                vertices = events[i,h] | events[h,k] | events[i,k]
                links.update(combinations(sorted(vertices),2))
    return out,links


def alphabet(polys,j,remaining):
    """Leading coefficients and powers at the nested positive base point."""
    def lead(p):
        return min((tuple(int(t[i]) for i in remaining),int(c)) for t,c in p.terms())

    letters = Counter()
    positive = []
    for p in polys:
        d = p.derivative(j)
        if not d:
            continue
        a,r = lead(p-d*X[j])
        b,s = lead(d)
        letter = Fraction(-r,s)
        assert letter in (-1,1)
        letters[str(letter)] += 1
        if letter>0:
            positive.append([u-v for u,v in zip(a,b,strict=True)])
    return dict(sorted(letters.items())),sorted(positive)


def replay(U,order):
    assert sorted(order)==list(range(12)) and order[:3]==(0,1,2)
    polys, links = [U],set()
    stages = []
    for n,j in enumerate(order[:-1]):
        letters,powers = alphabet(polys,j,order[n+1:])
        stages.append(dict(edge=j,polynomials=len(polys),pairs=len(links),
                           letters=letters,positive_orders=powers))
        polys, links = reduce_graph(polys,links,j)
        if n==2:
            # All rectangle endpoint factors occur in the ordered reduction.
            x,y,z = X[:3]
            A = U.derivative(0).derivative(1)
            rest = U-A*(x*y+y*z+z*x)
            B,C,D = [rest.derivative(r) for r in range(3)]
            E = rest-x*B-y*C-z*D
            for value in (A,B,C,D,E,(B+C-D)//2,(D+C-B)//2,(D+B-C)//2):
                unit, factors = value.factor()
                assert unit==1 and all(len(f)==1 or f in polys for f,_ in factors)
    assert not polys and not links
    return dict(scale=order[-1],stages=stages)


def main():
    r = build()
    result = {}
    for core in ('V8_2','V8_3','V8_4'):
        edges = SKEL[core]
        graph = nx.Graph(edges)
        assert nx.node_connectivity(graph)==3
        assert len(graph)==8 and len(edges)==12 and set(dict(graph.degree).values())=={3}
        U = kirchhoff(core)
        bare = [i for i in r['bare_outside'] if ROWS[i]['core']==core]
        first = [i for i in r['first_current_outside'] if ROWS[i]['core']==core]
        result[core] = dict(bare=len(bare),first=len(first),trees=len(U),
                            planar=nx.check_planarity(graph)[0],
                            triangles=sum(nx.triangles(graph).values())//3,
                            star_checks=[arms(U,edges,v) for v in range(8)])
        if core in ORDERS:
            result[core]['order'] = replay(U,ORDERS[core])
    assert sum(row['bare'] for row in result.values())==127
    assert sum(row['first'] for row in result.values())==139
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
