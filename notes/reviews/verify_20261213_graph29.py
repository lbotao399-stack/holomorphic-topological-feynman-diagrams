"""Replay graph 29 by eliminating its bivalent vertices before the current insertion.

Use python -B notes/reviews/verify_20261213_graph29.py from the repository root.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path
from types import SimpleNamespace
import json
import sys

from flint import fmpq, fmpq_mpoly_ctx, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / 'explore/circuit-general'
sys.path[:0] = [str(BASE / path) for path in
                ('fiveloop/source_rank', 'five-loop-completion', 'bulk3-star', 'cores')]
from check import input_cases, tree_flow, brute
from minor import SparseEngine
import current_minor
import wheel

TREE = (0, 1, 2, 5, 8, 10)
FIXED = (0, 1, 2, 3, 4, 7, 8)
EDGES = ((0, 1), (0, 3), (0, 5), (1, 5), (1, 6), (3, 5), (3, 6), (5, 6))
NODES = (0, 1, 3, 5)
PERM = (1, 0, 2, 7, 8, 5, 6, 3, 4, 9, 10)
R = fmpq_mpoly_ctx.get(tuple(f'r{i}' for i in range(8)))


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def fingerprint(poly):
    out = sha256()
    for p, v in poly.terms():
        out.update(bytes(int(i)+1 for i in p))
        out.update(f'{v}\n'.encode())
    return dict(terms=len(poly), sha256=out.hexdigest())


def matrix_det(matrix):
    result = 0
    for order in permutations(range(len(matrix))):
        sign = (-1)**sum(a > b for j, a in enumerate(order) for b in order[j+1:])
        result += sign*prod(row[j] for j, row in zip(order, matrix, strict=True))
    return result


def grounded():
    """Cramer polynomials for unit injections at each ungrounded vertex."""
    cond = fmpz_mpoly_ctx.get(tuple(f'g{i}' for i in range(8))).gens()
    incidence = [[int(a == v)-int(b == v) for v in NODES] for a, b in EDGES]
    lap = [[sum(g*row[i]*row[j] for g, row in zip(cond, incidence, strict=True))
            for j in range(4)] for i in range(4)]

    def resistance(poly):
        data = {}
        for powers, value in poly.terms():
            require(max(powers) <= 1, 'nonsquarefree conductance monomial')
            data[tuple(1-int(p) for p in powers)] = int(value)
        return R.from_dict(data)

    U = resistance(matrix_det(lap))
    result = {}
    for j, source in enumerate(NODES):
        potentials = {}
        for k, vertex in enumerate(NODES):
            m = [row[:] for row in lap]
            for t in range(4):
                m[t][k] = int(j == t)
            potentials[vertex] = matrix_det(m)
        potentials[6] = 0
        for idx, (a, b) in enumerate(EDGES):
            result[idx, source] = resistance(cond[idx]*(potentials[a]-potentials[b]))
        for vertex in NODES+(6,):
            y = sum((int(vertex == a)-int(vertex == b))*result[i, source]
                    for i,(a,b) in enumerate(EDGES))
            require(y == (int(vertex == source)-int(vertex == 6))*U, 'grounded current law')
    return U, result


def original():
    (_, _, graph, sources), = [r for r in input_cases() if r[:2] == ('D2', 29)]
    require(tuple(graph.edges[e] for e in FIXED) == EDGES[:-1] and graph.root == 6,
            'original labels')
    require(tuple(graph.edges[e] for e in (5, 6, 9, 10)) ==
            ((2, 5), (2, 6), (4, 5), (4, 6)), 'chain order')
    require(sources[1] == sources[3], 'transposition is not source preserving')
    flow = [[int(x) for x in row] for row in tree_flow(graph, sources, TREE)]
    engine = SparseEngine.__new__(SparseEngine)
    engine.max_terms = 1500000
    proxy = SimpleNamespace(C=graph.cycle_matrix(TREE), n=5, N=11)
    raw = current_minor.numerator(proxy, sources, flow, determinant=engine._determinant)
    ctx = raw.context()
    require(raw.compose(*(ctx.gens()[e] for e in PERM)) == -raw, 'density transposition')
    return graph, sources, raw


@lru_cache(None)
def branch_weights(a, b, c, d):
    u, v = a+b, c+d
    require(0 < u < 7 and 0 < v < 7 and u+v > 7, 'invalid branch parameters')
    beta = lambda h, k: fmpq(factorial(h-1)*factorial(k-1), factorial(h+k-1))
    return (beta(a,b)*beta(c,d)*beta(7-u,7-v), fmpq(b,u), fmpq(d,v),
            fmpq(a*b, u*u*(u+1)), fmpq(c*d, v*v*(v+1)))


def compress(raw, sources):
    """Moments before insertion. Integrate at pole seven, retaining the source at 5."""
    data = [defaultdict(fmpq) for _ in range(6)]
    for monomial, c in raw.terms():
        p = tuple(map(int, monomial))
        chain = tuple(p[e]+1 for e in (5, 6, 9, 10))
        factor, left, right, var_l, var_r = branch_weights(*chain)
        v = factor*int(c)
        key = tuple(p[e] for e in FIXED)+(sum(chain)-8,)
        data[0][key] += v
        mu = [s*left + t*right for s, t in zip(sources[2], sources[4])]
        for a in range(2):
            data[a+1][key] += v*mu[a]
        for a, b in ((0, 0), (0, 1), (1, 1)):
            cov = sources[2][a]*sources[2][b]*var_l + sources[4][a]*sources[4][b]*var_r
            data[3+a+b][key] += v*(mu[a]*mu[b]+cov)
    return [R.from_dict({k:v for k, v in d.items() if v}) for d in data]


def checks(graph, sources, raw, U, current):
    samples = []
    for t in (list(range(1, 12)), [7, 2, 17, 5, 23, 3, 29, 13, 19, 11, 37]):
        den = brute.symanzik_U(graph, t)
        bare = brute.density(graph, t, sources, check_basic=True).rational()
        require(int(raw(*t)) == bare*den**7, 'grounded density')
        y = brute.currents(graph, t, sources)
        u, v = t[5]+t[6], t[9]+t[10]
        times = [t[e] for e in FIXED]+[fmpq(u*v,u+v)]
        local_U = U(*times)
        require(str(local_U*(u+v)) == str(den), 'parallel Kirchhoff factor')
        for e in FIXED:
            for a in range(2):
                shift = sources[2][a]*fmpq(t[6],u) + sources[4][a]*fmpq(t[10],v)
                predicted = sum(sources[j][a]*current[FIXED.index(e),j] for j in NODES)
                predicted += shift*current[FIXED.index(e),5]
                require(str(predicted(*times)/local_U) == str(y[e][a]), 'current sample')
        samples.append(dict(resistances=t, density=str(bare), U=str(den)))
    return samples


@lru_cache(None)
def proper_faces():
    faces = []
    for size in (3, 4):
        for vs in combinations(NODES+(6,), size):
            edges = [j for j, (x,y) in enumerate(EDGES) if x in vs and y in vs]
            if len(edges) >= size:
                faces.append((edges, len(edges)-size+1))
    return faces


@lru_cache(None)
def wheel_key(a, q):
    # Hub 5, rim 0 -> 3 -> 6 -> 1 -> 0. Proper induced subgraph inequalities
    # suffice since every power is strictly below q.
    for edges, loops in proper_faces():
        require(sum(a[j] for j in edges) > loops*q, 'proper wheel face')
    return wheel.indices((a[2], a[5], a[7], a[3]), (a[1], a[6], a[4], a[0]), q)


def integrate(poly, q):
    groups = defaultdict(fmpq)
    for powers, value in poly.terms():
        a = tuple(int(x)+1 for x in powers)
        h, factor = wheel_key(a, q)
        groups[h] += value*factor
    ans = Counter()
    for h, value in groups.items():
        if value:
            for weight, c in wheel.period(q, h):
                ans['1' if not weight else f'z{weight}'] += Q(str(value))*c
    return dict(nonzero_groups=sum(map(bool, groups.values())),
                channels={k: str(v) for k, v in sorted(ans.items()) if v})


def quadrature(size):
    """Integrate the interpolation polynomial on interior rational nodes."""
    nodes = [Q(i,size+1) for i in range(1, size+1)]
    weights = []
    for x in nodes:
        poly = [Q(1)]
        for y in nodes:
            if y != x:
                poly = [(b-y*a)/(x-y) for a,b in zip(poly+[0], [0]+poly)]
        weights.append(sum(v/(i+1) for i,v in enumerate(poly)))
    require(all(sum(w*x**i for x,w in zip(nodes,weights)) == Q(1,i+1)
                for i in range(size)), 'cubature rule')
    return list(zip(nodes, weights))


def fibre(graph, sources, U, polynomials):
    """Check all merged numerator values against the original grounded density."""
    from itertools import product
    lengths = [2,3,5,7,11,13,17,19]
    merged = Q(lengths[-1])
    points = 0
    observations = defaultdict(Q)
    for (w,r), (x,s), (y,t) in product(quadrature(5), quadrature(7), quadrature(7)):
        times = [Q(0)]*11
        for e,z in zip(FIXED, lengths[:-1]):
            times[e] = Q(z)
        u, v = merged/w, merged/(1-w)
        times[5], times[6] = u*(1-x), u*x
        times[9], times[10] = v*(1-y), v*y
        jacobian = u*v*merged/(w*(1-w))**2
        scalar = r*s*t*jacobian*brute.density(graph, times, sources).rational()
        currents = brute.currents(graph, times, sources)
        for word in polynomials:
            observations[word] += scalar*prod(currents[e][a] for e,a in word)
        points += 1
    den = Q(str(U(*lengths)))
    for word, value in observations.items():
        require(value * den**(7+len(word)) == Q(str(polynomials[word](*lengths))),
                ('independent cubature', word))
    return dict(resistances=lengths, grounded_points=points,
                values=[str(observations[word]) for word in polynomials])


def zeta_bounds(s):
    integral = sum(Q(2*(-2)**j*comb(i,j), 3**(i+1)*(j+1)**s)
                   for i in range(80) for j in range(i+1))
    ratio = Q(2**(s-1), 2**(s-1)-1)
    return integral*ratio, (integral+Q(1, 3**80))*ratio


def rows_matrix(channels):
    return [Q(channels.get(label, '0')) for label in ('1', 'z3', 'z5')]


def real_bounds(first, second):
    from math import floor, ceil
    basis = ((Q(1), Q(1)), zeta_bounds(3), zeta_bounds(5))
    def interval(row):
        ends = [[x*c for x in pair] for c,pair in zip(row,basis,strict=True)]
        return sum(map(min,ends)), sum(map(max,ends))

    def bounds(pair):
        a,b = floor(pair[0]*2**80), ceil(pair[1]*2**80)
        require(a*b > 0 and b-a == 1, 'sign or width')
        return [str(a), str(b)]

    def multiply(pair, other):
        vals = [x*y for x in pair for y in other]
        return min(vals),max(vals)

    x = multiply(interval(first[3,0]), interval(first[4,1]))
    y = multiply(interval(first[3,1]), interval(first[4,0]))
    return dict(denominator=str(2**80), determinant=bounds((x[0]-y[1], x[1]-y[0])),
                first={f'{e},{j}': bounds(interval(r)) for (e,j), r in first.items()},
                second={f'{j},{k}': bounds(interval(r)) for (j,k), r in second.items()})


def quartic(first, second):
    from math import gcd, lcm
    # Expand in increasing powers of y at x=1. The mixed moment occurs twice.
    poly = [Q(0)] * 5
    for a in range(2):
        for b in range(2):
            for i,j in ((0,0), (0,1), (1,1)):
                minor = matrix_det([first[3,a], first[4,b], second[i,j]])
                poly[a+b+i+j] += minor*(1 if i == j else 2)
    denominator = lcm(*(v.denominator for v in poly))
    integers = [int(denominator*v) for v in poly]
    require(gcd(*integers) == 1, 'content')
    mod7 = [sum(c*t**j for j,c in enumerate(integers)) % 7 for t in range(7)]
    mod7.append(integers[-1] % 7)
    require(all(mod7), 'rational direction obstruction')
    return dict(denominator=str(denominator), coefficients=list(map(str,integers)), mod7=mod7,
                alternate_first_minor=str(matrix_det([first[3,0],first[3,1],first[4,0]])))


def tensor(graph, first):
    require(all(first[0,a][j] == first[3,a][j]+first[4,a][j]
                for a in range(2) for j in range(3)), 'first conservation')
    result = []
    for e in range(11):
        source = e if (e,0) in first else PERM[e]
        sign = 1 if source == e else -1
        result.append([[sign*x for x in first.get((source,a), (Q(0),)*3)] for a in range(2)])
    for v in range(7):
        for a in range(2):
            for j in range(3):
                require(sum((int(v==u)-int(v==w))*result[e][a][j]
                            for e,(u,w) in enumerate(graph.edges)) == 0,
                        ('first tensor',v,a,j))
    return [[list(map(str, row)) for row in pair] for pair in result]


def compare(other, result):
    supplied = other['sources']
    if len(supplied) == 6:
        supplied = supplied + [[-sum(v) for v in zip(*supplied)]]
    require(other['index'] == result['index'] and other['edges'] == result['original_edges']
            and supplied == result['sources'], 'original graph')
    require(other['numerator_terms'] == result['original_numerator']['terms'], 'bare size')
    key = lambda entry: tuple(map(tuple, entry['word']))
    ours = {key(row): row for row in result['integrals']}
    expected = set(ours) - {((0,0),), ((0,1),)}
    require(len(other['integrations']) == len(expected) and
            {key(row) for row in other['integrations']} == expected, 'direct words')
    for entry in other['integrations']:
        item = ours[key(entry)]
        require(entry['level'] == item['q'] and entry['wheel_terms'] == item['numerator']['terms']
                and entry['terms_sha256'] == item['numerator']['sha256']
                and entry['channels'] == item['channels'], ('direct comparison', entry['word']))
    restored = [[[row.get(k, '0') for k in result['channel_order']] for row in pair]
                for pair in other['first_currents']]
    require(restored == result['first_edge_major'], 'full first tensor')
    d = result['direction_determinant']
    require(other['quartic_denominator'] == int(d['denominator'])
            and other['quartic_coefficients'] == list(map(int,d['coefficients']))
            and other['residues'] == d['mod7'], 'quartic mismatch')


def run():
    graph, sources, raw = original()
    U, currents = grounded()
    grounded_checks = checks(graph, sources, raw, U, currents)
    raw_digest = fingerprint(raw)
    parts = compress(raw, sources)
    del raw
    constant = {(e,j): sum(sources[k][j]*currents[e,k] for k in NODES)
                for e in (0,3,4) for j in range(2)}
    # These three original edges retain exactly the same index after the merge.
    polynomials = {(): parts[0]}
    for (e,j), form in constant.items():
        polynomials[(e,j),] = parts[0]*form + parts[1+j]*currents[e,5]
    h = currents[3,5]
    for j,k in ((0,0), (0,1), (1,1)):
        a, b = constant[3,j], constant[3,k]
        polynomials[(3,j),(3,k)] = (parts[0]*a*b + h*(parts[j+1]*b+parts[k+1]*a)
                                     + parts[3+j+k]*h*h)
    control = fibre(graph, sources, U, polynomials)
    first, second, records = {}, {}, []
    for word, poly in polynomials.items():
        q = 7+len(word)
        result = integrate(poly, q)
        if not word:
            require(not result['channels'], 'bare integral must vanish')
        elif len(word) == 1:
            first[word[0]] = rows_matrix(result['channels'])
        else:
            second[word[0][1], word[1][1]] = rows_matrix(result['channels'])
        records.append(dict(word=list(map(list,word)), q=q, numerator=fingerprint(poly), **result))
    balanced = sources + [[-sum(v) for v in zip(*sources)]]
    return dict(index=29, original_edges=list(map(list,graph.edges)), sources=balanced,
                tree=list(TREE), original_numerator=raw_digest,
                grounded_checks=grounded_checks, cubature=control,
                compressed=[fingerprint(p) for p in parts],
                integrals=records, intervals=real_bounds(first, second),
                first_edge_major=tensor(graph,first), channel_order=['1','z3','z5'],
                direction_determinant=quartic(first,second))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Record the verified values')
    args = parser.parse_args()
    result = run()
    compare(json.loads((BASE/'zigzag-angular/graph29.json').read_text()), result)
    receipt = HERE / '2026-12-13-graph29.json'
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    else:
        require(json.loads(receipt.read_text()) == result, 'receipt mismatch')
    for entry in result['integrals']:
        print(entry['word'], entry['channels'])
    print('modulo seven', result['direction_determinant']['mod7'])
