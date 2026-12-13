"""An unintegrated planar identity on arbitrary conserved original edge currents."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SIX = ROOT / 'explore/five-d-cs-costello/order-six'

# The first three formal vectors are external. Four more are freely
# assignable chord currents. The fourth external input is minus their sum.
def unit(i):
    return tuple(int(j == i) for j in range(7))


def neg(a):
    return tuple(-x for x in a)


def add(a, b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def det(a, b):
    # A key (i,j) denotes the first coordinate of vector i times the
    # second coordinate of vector j, in a polynomial ring on 14 variables.
    return {(i,j): x*b[j]-a[j]*y for i,(x,y) in enumerate(zip(a,b,strict=True))
            for j in range(7) if x*b[j] != a[j]*y}


def multiply(total, p, q, weight):
    if not weight:
        return
    for (i,j), a in p.items():
        for (k,l), b in q.items():
            total[min(i,k),max(i,k),min(j,l),max(j,l)] += weight*a*b


def brackets(edges, order, sources):
    # Build a tree by attaching vertices first encountered in breadth-first order.
    tree = []
    todo = [0]
    seen = {0}
    for a in todo:
        for e, (u,v) in enumerate(edges):
            if a in (u,v):
                b = u+v-a
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
                    tree.append((e,a,b))
    check(len(tree) == 9, 'tree')
    incoming = [unit(-1)]*6 + [sources[j] for j in order]
    currents = {}
    chords = set(range(13)) - {e for e,a,b in tree}
    check(len(chords)==4,'chords')
    for j,e in enumerate(sorted(chords),3):
        u,v = edges[e]
        currents[e] = unit(j)
        incoming[u] = add(incoming[u],neg(currents[e]))
        incoming[v] = add(incoming[v],currents[e])
    for e,a,b in reversed(tree):
        currents[e] = incoming[b] if edges[e][0] == b else neg(incoming[b])
        incoming[a] = add(incoming[a],incoming[b])
    values = []
    for v in range(10):
        momenta = [sources[order[v-6]]] if v>=6 else []
        for e,(left,right) in enumerate(edges):
            if left == v:
                momenta.append(neg(currents[e]))
            elif right == v:
                momenta.append(currents[e])
        a,b,c = momenta
        check(not any(add(a,add(b,c))), 'momentum conservation')
        values.append(det(a,b))
    return values


def trace(tensor, order):
    result = 0
    for term in tensor:
        if len(term['trace']) != 1:
            continue
        word = [order[j] for j in term['trace'][0]]
        start = word.index(0)
        if word[start:]+word[:start] == [0,1,2,3]:
            result += dict(term['rank_coefficients']).get(4,0)
    return result


def check(condition, message):
    if not condition:
        raise ArithmeticError(str(message))


def verify():
    paths = [ROOT/'deepen/o3/higher_orders/four-loop-graphs.json',
             SIX/'census/four_loop_quadratic_colors.json']
    graphs, tensors = [json.loads(p.read_text()) for p in paths]
    check(len(graphs)==len(tensors)==50,'graph census')
    sources = [unit(i) for i in range(3)] + [(-1,-1,-1,0,0,0,0)]
    phase = Counter()
    for a,b in combinations(sources,2):
        phase.update(det(a,b))
    nonzero, checked = [], 0
    for index,(graph,data) in enumerate(zip(graphs,tensors,strict=True)):
        edges = [(a,b) for chain in graph['chains'] for a,b in zip(chain,chain[1:])]
        terms = {(t['vertex'],)*2:t['tensor'] for t in data['one_order_two']}
        terms.update({tuple(t['vertices']):t['tensor'] for t in data['two_order_one']})
        check(set(terms)==set(combinations_with_replacement(range(10),2)), 'placements')
        count = 0
        for order in permutations(range(4)):
            marks = brackets(edges,order,sources)
            total = Counter()
            bare = trace(data['bare'], order)
            multiply(total, phase, phase, -bare)
            for (v,w), weight in terms.items():
                coeff = trace(weight,order)
                multiply(total, marks[v], marks[w], coeff if v==w else 2*coeff)
            check(not any(total.values()), (index,order,'quadratic planar phase'))
            count += bool(bare)
            checked += 1
        if count:
            nonzero.append([index,count])
    return {'original_graphs':len(graphs), 'permutation_identities':checked,
            'formal_independent_two_vectors':7,
            'compared_polynomial_positions':checked*(7*8//2)**2,
            'nonzero_rank_four_trace_counts':nonzero,
            'input_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths}}


if __name__ == '__main__':
    print(json.dumps(verify(),sort_keys=True,indent=2))
