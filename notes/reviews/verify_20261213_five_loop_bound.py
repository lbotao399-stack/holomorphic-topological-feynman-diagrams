"""Independent graph, current and sharpness controls for the C^2 five-loop bound."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from hashlib import sha256
from math import comb, factorial, prod
from pathlib import Path
import json

import networkx as nx
from flint import fmpq_mat, fmpz_mat

BASE = Path(__file__).resolve().parents[2] / 'explore' / 'circuit-general'
Z = BASE / 'zigzag-angular'


def read(path):
    return json.loads(path.read_text())


def require(test, context):
    if not test:
        raise ArithmeticError(context)


def advance(graphs):
    """Both Henneberg moves on unlabeled representatives. No catalog import."""
    grouped = defaultdict(list)
    for g in graphs:
        n = len(g)
        for u, v in combinations(range(n), 2):
            extra = [None]
            if g.has_edge(u, v):
                extra += [w for w in g if w not in (u, v)]
            for w in extra:
                h = g.copy()
                h.add_edges_from(((n, u), (n, v)))
                if w is not None:
                    h.remove_edge(u, v)
                    h.add_edge(n, w)
                bucket = grouped[tuple(sorted(d for _, d in h.degree))]
                if not any(nx.is_isomorphic(h, old) for old in bucket):
                    bucket.append(h)
    return [g for bucket in grouped.values() for g in bucket]


def classify(g, families):
    """Suppress every possible bivalent vertex, coalescing parallel pairs."""
    if len(g) == 2:
        return {'SP'}
    choices = [v for v in g if g.degree(v) == 2]
    if not choices:
        names = {name for name, h in families.items() if nx.is_isomorphic(h, g)}
        require(len(names)==1, ('Terminal core', list(g.edges)))
        return names
    answers = set()
    for vertex in choices:
        h = g.copy()
        u,v = h[vertex]
        h.remove_node(vertex)
        h.add_edge(u, v)
        answers.update(classify(h, families))
    return answers


def count_cycles(edges, n, mask):
    labels = list(range(n))
    count = 0
    for j, (u, v) in enumerate(edges):
        if mask & (1 << j):
            a, b = labels[u], labels[v]
            count += int(a == b)
            labels = [a if t == b else t for t in labels]
    return count


def current_test(g):
    """One conductance point. All independent balanced sources and log derivatives."""
    edges = sorted(tuple(sorted(e)) for e in g.edges)
    n, m = len(g), len(edges)
    incidence = [[int(u == t)-int(v == t) for u,v in edges] for t in range(n-1)]
    b = fmpq_mat(incidence)
    weighted = fmpq_mat([[a*(j+1) for j,a in enumerate(row)] for row in incidence])
    laplace = b*weighted.transpose()
    response = weighted.transpose()*laplace.inv()
    indicators, moments, masks, weights = [], [], [], []
    for chosen in combinations(range(m), n-1):
        minor = fmpz_mat([[row[e] for e in chosen] for row in incidence])
        if not minor.det():
            continue
        flow = minor.inv()
        weight = prod(e+1 for e in chosen)
        currents = [0]*(m*(n-1))
        for j,e in enumerate(chosen):
            for t in range(n-1):
                currents[e*(n-1)+t] = weight*int(flow[j,t])
        indicators.append([1]+[int(e not in chosen) for e in range(m)])
        masks.append(sum(1 << j for j in range(m) if j not in chosen))
        moments.append([weight]+currents)
        weights.append(weight)
    total = sum(weights)
    indicators = fmpz_mat(indicators)
    require(indicators.rank() == m, 'Affine dimension')
    require(total == laplace.det(), 'Tree polynomial')
    sums = fmpz_mat(moments).transpose()*indicators
    transfer = response*b
    for e,t in product(range(m), range(n-1)):
        j = 1+e*(n-1)+t
        require(sums[j,0] == total*response[e,t], 'Edge current')
        for k in range(m):
            derivative = (transfer[e,k]-int(e==k))*response[k,t]
            require(total*sums[j,k+1]-sums[j,0]*sums[0,k+1] == total**2*derivative,
                    'Resistance derivative')
    for mask in range(1, (1 << m)-1):
        rank = count_cycles(edges, n, mask)
        values = [(mask & t).bit_count() for t in masks]
        require(min(values)==rank and max(values)>rank, ('Improper face', mask))
    return Counter(trees=len(masks), source_currents=m*(n-1),
                   source_derivatives=m*m*(n-1), faces=(1 << m)-2)


def census():
    families = {s['name']:nx.Graph(s['edges']) for s in read(BASE/'fiveloop/skel5.json')}
    families.update(K4=nx.complete_graph(4), W4=nx.wheel_graph(5),
                    prism=nx.circular_ladder_graph(3), K33=nx.complete_bipartite_graph(3,3))
    reference = read(Z/'earlier.json')['census']
    historical = [nx.Graph(record['edges']) for record in read(Z/'historical.json')['cases']]
    graphs = [nx.complete_graph(2)]
    counts = []
    for n in range(3,8):
        graphs = advance(graphs)
        data = Counter()
        cores = Counter()
        labels = 0
        mapped = []
        row = reference[n-3]
        for g in graphs:
            require(nx.is_biconnected(g) and len(g)==n and g.size()==2*n-3, 'Graph shape')
            require(all(g.subgraph(vs).size()<=2*s-3 for s in range(2,n)
                        for vs in combinations(range(n),s)), 'Subset sparsity')
            automorphisms = nx.algorithms.isomorphism.GraphMatcher(g,g).isomorphisms_iter()
            labels += factorial(n)//sum(1 for _ in automorphisms)
            data.update(current_test(g))
            result = classify(g, families)
            require(len(result)==1, result)
            core, = result
            cores[core] += 1
            if n == 7:
                j, = [i for i,h in enumerate(historical) if nx.is_isomorphic(g,h)]
                require(j in row['groups'][core], ('Historical index', j, core))
                mapped.append(j)
        if n == 7:
            require(sorted(mapped)==list(range(70)), 'Historical coverage')
        require(labels==row['labeled'] and len(graphs)==row['graphs'], 'Total count')
        require(cores=={k:len(v) for k,v in row['groups'].items()}, 'Core census')
        counts.append(dict(loops=n-2, graphs=len(graphs), labeled=labels, **data))
    return counts


def sharpness():
    order = ['1','z3','z5','z3*z3','z7']
    cases = {}
    for graph, core, indices in ((66,'V7_0',[0,1,2,3,6]),
                                 (67,'V7_3',list(range(5))),
                                 (68,'V7_2',list(range(5)))):
        table = read(BASE/'fiveloop'/'tables'/f'{core}_q3.json')
        values = table['values']
        digest = sha256(json.dumps(values,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        require(digest == read(Z/f'control{graph}.json')['values_sha256'], 'Wrong table')
        edges = table['edges']
        powers = [values[i][0] for i in indices]
        require(all(sum(a)==15 and min(a)>0 and max(a)<3 for a in powers), 'Scalar weight')
        minimum = 99
        for mask in range(1,(1 << len(edges))-1):
            rank = count_cycles(edges, 7, mask)
            minimum = min(minimum, *(sum(p for j,p in enumerate(a) if mask & (1<<j))-3*rank
                                      for a in powers))
        require(minimum > 0, 'Divergent scalar witness')
        matrix = [[Fraction(values[i][1].get(key,'0')) for key in order] for i in indices]
        determinant = sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(5),2)) *
                          prod(matrix[i][p[i]] for i in range(5)) for p in permutations(range(5)))
        require(determinant, 'Degenerate scalar witnesses')
        cases[core] = dict(indices=indices, determinant=str(determinant), minimum_margin=minimum)
    return dict(columns=order, cases=cases)


def angular(d, h, t):
    """Coefficient of the t-th Taylor power computed before expanding W=z-b."""
    coefficients = [0]*(d+1)
    for j in range(d+1):
        poly = [h,1]
        for k in range(j+1,d+1):
            poly = [u*(h-k)+v for u,v in zip(poly+[0],[0]+poly)]
        if t >= len(poly):
            continue
        scale = poly[t]*comb(d+j,j)*factorial(d)//factorial(d-j)
        for u in range(d-j+1):
            coefficients[u] += (-1)**(d-u)*scale*comb(d-j,u)
    return coefficients


def exponents(q):
    """Check individual pole pairs before angular summation for every ordered input."""
    d = q-2
    support = {}
    for h in range(-d,d+1):
        for t in range(3):
            values = angular(d,h,t)
            if t == 0:
                target = [(-1)**d*factorial(d)*h*comb(d-h,u)*comb(d+h,d-u)
                          for u in range(d+1)]
                require(values==target, 'Angular coefficient')
            support[h,t] = [u for u,c in enumerate(values) if c]
    counts = Counter()
    signatures = set()
    for length in (3,5):
        for powers in product(range(1,q),repeat=length):
            if length == 3:
                a,c,e = powers
                strict = a+c+e>q
                intervals = ((a,0),(c,e))
            else:
                a,b,c,v,e = powers
                strict = a+b+v>q and b+c+e>q and v+b+e<2*q and sum(powers)>2*q
                intervals = ((a,0),(b,v),(c,e))
            s = 0
            poles = Counter()
            for horizontal,radial in intervals:
                s -= radial
                poles.update(range(s+1,s+q-horizontal+1))
                s += q-horizontal
            require(strict == (max(poles)-min(poles)<=d), 'Strip bounds')
            if strict:
                counts['triangles' if length==3 else 'paths'] += 1
                signatures.add((length-1,s,tuple(sorted(poles.items()))))
    for weight,s,poles in signatures:
        for (p,i),(r,j) in product(poles,repeat=2):
            for a,b in product(range(1,i+1),range(1,j+1)):
                for t in range(3):
                    level = a+b-1-t
                    if level < weight-1 or (a==b and t==0):
                        continue
                    for u in support[p-r,t]:
                        valid = [0<=power<=s+d-1 for power in (s-r+u,s-p+d-u)]
                        require(level<=weight and (all(valid) if level==weight else any(valid)),
                                ('Failure of exponent bound',q,s,p,r,u,a,b,t))
                        counts['top' if level==weight else 'next'] += 1
    return dict(q=q, triangles=counts['triangles'], paths=counts['paths'],
                top=counts['top'], next=counts['next'])


if __name__ == '__main__':
    print(json.dumps(dict(census=census(), witnesses=sharpness(),
                          ordered_powers=[exponents(q) for q in range(2,10)]), indent=2))
