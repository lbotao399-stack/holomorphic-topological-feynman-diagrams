"""A direct tree-current check on graph 128 and a primal/dual complement check."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import factorial, prod
import sys

from flint import fmpq
import networkx as nx

from review import change_star
from transport import BASE, HERE, ROWS, Bulk3Periods, check, encoded
from tables import PRISM

sys.path.insert(0, str(BASE/'cores'))
import wheel


def dual_control():
    # Canonical missing-edge graph, in the order used in tables.dual.
    primal = [(0,2),(0,4),(0,3),(1,2),(1,4),(1,3),(4,2),(2,3),(3,4)]
    count = trees = 0
    for subset in combinations(range(9),4):
        left = nx.Graph()
        left.add_nodes_from(range(5))
        left.add_edges_from(primal[j] for j in subset)
        right = nx.Graph()
        right.add_nodes_from(range(6))
        right.add_edges_from(PRISM[j] for j in range(9) if j not in subset)
        check(nx.is_tree(left)==nx.is_tree(right), 'Failed dual tree complement')
        count += 1
        trees += int(nx.is_tree(left))
    return {'checked_subsets':count,'tree_pairs':trees}


def control():
    row = ROWS[128]
    record = json.loads((HERE/'graph_128.json').read_text())
    # The solver reconstructs this entry by exact relations. Compute
    # it instead on original edge zero in the first source direction.
    current = record['first_current_coefficients'][0][0]
    check(all(s['index']!=0 for s in record['scalar_sums']), 'Expected a reconstructed current')
    obj = Bulk3Periods(row, tree=record['cycle_tree'])
    edges = row['edges']
    u,v = edges[0]
    terms = {}
    # Removing edge zero from a tree containing it yields two trees.
    # Sum sources on the tail side to get the directed current.
    for omitted in combinations(range(1,16),5):
        graph = nx.Graph()
        graph.add_nodes_from(range(12))
        graph.add_edges_from(edges[j] for j in range(1,16) if j not in omitted)
        if nx.number_connected_components(graph)!=2:
            continue
        side = nx.node_connected_component(graph,u)
        if v in side:
            continue
        value = int(8 in side)-int(11 in side)
        if value:
            terms[tuple(int(j in omitted) for j in range(16))] = fmpq(value)
    polynomial = obj.context.from_dict(terms)*obj._bare
    weights = {}
    for p,x in polynomial.terms():
        p = tuple(map(int,p))
        alpha = tuple(sum(p[j]+1 for j in c.edges) for c in obj._chains)
        f = fmpq(prod(factorial(a) for a in p),prod(factorial(a-1) for a in alpha))
        weights[alpha] = weights.get(alpha,0)+x*f
    weights = {p:x for p,x in weights.items() if x}
    edges = [tuple(sorted(edge)) for edge in obj._core]
    sizes = [len(weights)]
    for center in (6,0):
        edges,weights = change_star(edges,weights,center,9)
        sizes.append(len(weights))

    graph = nx.Graph(edges)
    check(nx.is_isomorphic(graph,nx.wheel_graph(6)), 'Expected a five-spoke wheel')
    hub = next(v for v,d in graph.degree if d==5)
    graph.remove_node(hub)
    rim = nx.cycle_basis(graph)[0][::-1]
    order = [(hub,j) for j in rim]+list(zip(rim,rim[1:]+rim[:1]))
    perm = [edges.index(tuple(sorted(e))) for e in order]
    cuts = []
    vertices = sorted({x for e in edges for x in e})
    for n in range(2,len(vertices)):
        for subset in combinations(vertices,n):
            inside = [j for j,(a,b) in enumerate(edges) if a in subset and b in subset]
            loops = len(inside)-n+1
            if loops>0:
                cuts.append((inside,loops))
    groups = Counter()
    for p,c in weights.items():
        check(min(p)>0 and max(p)<9 and sum(p)==45, 'Incorrect wheel powers')
        check(all(sum(p[j] for j in cut)>9*loops for cut,loops in cuts), 'Wheel cut failed')
        ordered = tuple(p[j] for j in perm)
        h,s = wheel.indices(ordered[:5],ordered[5:],9)
        groups[h] += Fraction(str(c))*s
    result = Counter()
    for h,c in groups.items():
        if c:
            for weight,y in wheel.period(9,h):
                result['1' if weight==0 else 'z'+str(weight)] += c*y
    check(encoded(result)==current, 'Reconstructed current disagrees')
    return dict(index=128,edge=0,source_position=0,current_tree_terms=len(terms),
                original_numerator_terms=len(polynomial),retained_terms=sizes,
                histograms=len(groups),current=current,dual_prism=dual_control())


if __name__=='__main__':
    print(json.dumps(control(),indent=2))
