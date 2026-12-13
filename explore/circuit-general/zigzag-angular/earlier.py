"""Check the complete C^2 census through five loops and the earlier scalar routes.

Evaluate the prism, K5 minus one edge, and K3,3 by independent triangle
integrals at any convergent integer powers. Recompute the two-vertex
products by gluing tetrahedra in position space. See earlier.md.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb, factorial, prod
import os
from pathlib import Path
import sys

from flint import fmpq
import networkx as nx

BASE = Path(__file__).resolve().parents[1]
for name in ('atlas','fiveloop','three-stars'):
    sys.path.insert(0,str(BASE/name))
os.environ.setdefault('SV_WMAX','7')
from graphs_enum import admissible
import per5
import gutil
import wheel
from combine import plane
from star import ctx, star, norm
from plane import reduce_plane, evaluate


def require(test, message):
    if not test:
        raise ArithmeticError(str(message))


def digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def edge(u,v):
    return (u,v) if u<v else (v,u)


# The two triangular faces of the prism have numbers 3,4. Side faces
# numbered 0,1,2 are incident with the successive edges of the first triangle.
DUAL = {}
for i in range(3):
    for t in range(2):
        DUAL[edge(3*t+i,3*t+(i+1)%3)] = edge(3+t,i)
    DUAL[i,i+3] = edge((i-1)%3,i)

CORES = {name:nx.Graph(es) for name,es in {**per5.SKEL, **per5.FOUR}.items()}
CORES.update(K4=nx.complete_graph(4), W4=nx.wheel_graph(5))


def skeleton(g):
    """Parallel and series reductions on a multiset, stopping at a banana."""
    counts = Counter(edge(a,b) for a,b in g.edges)
    while len(counts)>1:
        repeated = next((e for e in counts if counts[e]>1),None)
        if repeated is not None:
            counts[repeated] -= 1
            continue
        graph = nx.Graph(list(counts))
        v = next((v for v,d in graph.degree if d==2),None)
        if v is None:
            names = [name for name,core in CORES.items() if nx.is_isomorphic(core,graph)]
            require(len(names)==1, ('unclassified',list(counts)))
            return names[0]
        a,b = graph[v]
        del counts[edge(v,a)], counts[edge(v,b)]
        counts[edge(a,b)] += 1
    return 'SP'


def count_labeled(n):
    """Test every labeled simple graph with the required number of edges."""
    edges = list(combinations(range(n),2))
    cuts = []
    for size in range(n-1,3,-1):
        for vs in combinations(range(n),size):
            mask = sum(1<<i for i,(u,v) in enumerate(edges) if u in vs and v in vs)
            cuts.append((mask,2*size-3))
    total = 0
    for selected in combinations(range(len(edges)),2*n-3):
        graph = sum(1<<j for j in selected)
        total += all((graph & mask).bit_count()<=bound for mask,bound in cuts)
    return total


def census():
    results = []
    for loops in range(1,6):
        n = loops+2
        labeled = count_labeled(n)
        graphs = list(admissible(2,loops))
        groups = defaultdict(list)
        count = 0
        for i,g in enumerate(graphs):
            require(len(g)==n and g.size()==2*n-3 and nx.is_biconnected(g), (loops,i))
            require(all(g.subgraph(vs).size()<=2*k-3 for k in range(2,n)
                        for vs in combinations(g.nodes,k)), ('sparsity',loops,i))
            require(all(not nx.is_isomorphic(g,h) for h in graphs[:i]),('duplicate',loops,i))
            matcher = nx.algorithms.isomorphism.GraphMatcher(g,g)
            aut = sum(1 for _ in matcher.isomorphisms_iter())
            count += factorial(n)//aut
            groups[skeleton(g)].append(i)
        require(count==labeled,('missing labeled graph',loops,count,labeled))
        results.append(dict(loops=loops,labeled=labeled,graphs=len(graphs),
                            groups=dict(sorted(groups.items()))))
    return results


def star_period(family, edges, alpha, q):
    """Scalar period for canonical labelled cores, in any edge order."""
    edges = tuple(edge(u,v) for u,v in edges)
    require(set(edges)==set(per5.FOUR.get(family,per5.SKEL.get(family,()))),family)
    require(len(edges)==9 and gutil.convergent(edges,alpha,q),('convergence',family,q,alpha))
    if family == 'prism':
        powers = {DUAL[e]:v for e,v in zip(edges,alpha)}
    else:
        powers = {e:q-v for e,v in zip(edges,alpha)}
    require(all(0<v<q for v in powers.values()),'position powers')
    # Hubs 0,1,2 are at the origin, the unit point and z.
    p = ctx.constant(fmpq(prod(factorial(v-1) for v in powers.values()), factorial(q-1)))
    a = powers.get((0,2),0)
    b = powers.get((1,2),0)
    d = 0
    for leaf in range(3,6 if family=='K33' else 5):
        u,v,w = (powers[s,leaf] for s in (0,1,2))
        t,i,j,k = star(q,u,v,w)
        p *= t
        a,b,d = a+i,b+j,d+k
    p,a,b,d = norm(p,a,b,d)
    terms = ((int(i)-a,int(j)-b,-d,int(n),int(s),int(t),str(c))
             for (i,j,s,t,n),c in p.terms())
    value = evaluate(reduce_plane(plane(q,terms)))
    labels = {'1','z3','z5','z3*z3'} if family=='K33' else {'1','z3','z5'}
    require(set(value)<=labels,('period labels',family,value))
    return value


def check_stars():
    prism = per5.PRISM
    dual = tuple(DUAL[e] for e in prism)
    require(set(dual)==set(per5.SKEL['K5-e']), 'dual edge match')
    require(set(gutil.cotrees(prism))==set(gutil.spanning_trees(dual)), 'dual spanning trees')
    checks = []
    for family in ('prism','K33'):
        for q in (3,4,5):
            ref = json.loads((BASE/'cores'/'tables'/f'{family}_q{q}.json').read_text())
            edges = tuple(map(tuple,ref['edges']))
            require(edges==per5.FOUR[family] and int(ref['q'])==q, 'table metadata')
            values = []
            for alpha,expected in ref['values']:
                result = star_period(family,edges,alpha,q)
                require(result==expected,(family,q,alpha,result,expected))
                if family=='prism':
                    direct = star_period('K5-e',dual,[q-a for a in alpha],q)
                    require(direct==result,('dual value',q,alpha))
                values.append([alpha,result])
            checks.append(dict(family=family,q=q,orbits=len(values),sha256=digest(values)))
    return dict(tree_complements=len(gutil.cotrees(prism)), tables=checks)


def glued(family,alpha,q):
    """Two tetrahedra joined along two terminals or separated by one more link."""
    require(family in ('K4+K4','V7_1'),family)
    edges = per5.SKEL[family]
    require(gutil.convergent(edges,alpha,q),'divergent glued input')
    powers = dict(zip(edges,alpha))
    parts = []
    for x,y,t in ((1,2,5),(3,4,5 if family=='K4+K4' else 6)):
        spoke = [powers[0,x],powers[0,y]]
        rim = [powers[x,y],powers[y,t],powers[x,t]]
        s = 3*q-sum(spoke+rim)
        require(0<s<q,('virtual power',s))
        value = wheel.integrate(spoke+[s],rim,q)
        require(set(value)<={0,3},'tetrahedron')
        parts.append((s,value))
    (a,first),(b,second) = parts
    if family=='K4+K4':
        require(a+b==q,'pair sum')
        numerator = factorial(q-1)
    else:
        require(a+b==q+powers[5,6],'link sum')
        numerator = factorial(q-1)*factorial(powers[5,6]-1)
    scale = Fraction(numerator,factorial(a-1)*factorial(b-1))
    result = Counter()
    for i,u in first.items():
        for j,v in second.items():
            result[{0:'1',3:'z3',6:'z3*z3'}[i+j]] += scale*u*v
    return {k:str(v) for k,v in sorted(result.items()) if v}


def check_products():
    checks = []
    for family in ('K4+K4','V7_1'):
        edges = per5.SKEL[family]
        for q in range(2,8):
            if q<=3:
                candidates = gutil.compositions(5*q,len(edges),1,q-1)
                vectors = [a for a in candidates if gutil.convergent(edges,a,q)]
            else:
                # Lift one preceding vector along each spanning-tree complement.
                old = vectors[0]
                vectors = [tuple(v+(i in subset) for i,v in enumerate(old))
                           for subset in gutil.cotrees(edges)]
            values = []
            for a in vectors:
                value = glued(family,a,q)
                reference = {k:str(v) for k,v in per5.period(edges,list(a),q).items()}
                require(value==reference,('gluing',family,q,a,value,reference))
                values.append([a,value])
            checks.append(dict(family=family,q=q,vectors=len(values),sha256=digest(values)))
    return checks


def check_wheels():
    values = {}
    for spokes in (3,4,5):
        for q in range(2,spokes):
            v = wheel.integrate([q-1]*spokes,[1]*spokes,q)
            require(v==wheel.radial_master(spokes,q), ('radial wheel',spokes,q))
            if q==2:
                require(v=={2*spokes-3:comb(2*spokes-2,spokes-1)},'unit wheel')
            values[f'{spokes},{q}'] = {k:str(c) for k,c in sorted(v.items())}
    return values


if __name__=='__main__':
    print(json.dumps(dict(census=census(),wheel_controls=check_wheels(),
                          glued_controls=check_products(),star_controls=check_stars()),indent=2))
