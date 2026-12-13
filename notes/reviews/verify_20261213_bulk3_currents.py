"""Verify all 22 bulk3 star-route first-current tensors in the original labels.

Default mode uses only the original census and archived rational answers.
From the repository root, install the Python packages listed in
explore/circuit-general/bulk3-star/requirements.txt and run

    python -B notes/reviews/verify_20261213_bulk3_currents.py

For a separate exact integral, run one graph per process, for example

    python -B notes/reviews/verify_20261213_bulk3_currents.py 78 --current 2

The slot is three times the zero-based original edge index plus the
zero-based source position. Each sample must be a reconstructed entry.
The calculation shares the original bare minor and the inherited scalar
periods. It independently obtains the directed tree currents, integrates
chain fractions, reverses the star route (omitting center 4 on the
four-spoke cases), checks the terminal cuts and contracts via the
second wheel implementation or a new table edge map.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path
import json
import sys

import networkx as nx
from flint import fmpq, fmpq_mat

BASE = Path(__file__).resolve().parents[2] / 'explore/circuit-general'
STAR = BASE / 'bulk3-star'
SLOTS = {78: 2, 83: 14, 85: 14, 94: 2, 99: 2, 104: 14, 110: 13,
         114: 2, 119: 14, 125: 25, 128: 2, 132: 2, 137: 11, 145: 14,
         147: 14, 153: 14, 218: 2, 242: 14, 243: 14, 317: 11, 318: 2, 319: 29}
LABELS = ('1', 'z3', 'z5', 'z7', 'z3*z3')
CENSUS = json.loads((BASE / 'fiveloop/enum_d3.json').read_text())['bulk3']


def check(ok, msg):
    if not ok:
        raise ArithmeticError(str(msg))


def channels(value):
    check(value.keys() <= set(LABELS), 'unknown channel')
    return [fmpq(value.get(k, '0')) for k in LABELS]


def bounds():
    # In the integral of 1/(1+x) against normalized (-log x)^(s-1),
    # expand about x=1/2. The remainder is ((1-2x)/3)^72/(1+x).
    result = [(Q(1), Q(1))]
    for s in (3, 5, 7):
        total = sum(Q(2*(-2)**j * comb(m, j), 3**(m+1)*(j+1)**s)
                    for m in range(72) for j in range(m+1))
        factor = Q(2**(s-1), 2**(s-1)-1)
        result.append((total*factor, (total+Q(1, 3**72))*factor))
    return result+[tuple(z*z for z in result[1])]


def sign(row, intervals):
    if not any(row):
        return 0
    terms = [[Q(str(v))*x for x in ends] for v, ends in zip(row, intervals, strict=True)]
    lo, hi = sum(map(min, terms)), sum(map(max, terms))
    check(lo*hi > 0, 'inconclusive interval')
    return 1 if lo > 0 else -1


def diag(entries):
    return fmpq_mat([[x*int(i == j) for j in range(len(entries))]
                     for i, x in enumerate(entries)])


def orientation(edges):
    # Build a cycle frame from a nullspace in reverse chord order.
    incidence = fmpq_mat([[int(a == v)-int(b == v) for v in range(11)] for a, b in edges])
    bt = incidence.transpose()
    reduced, rank = bt.rref()
    check(rank == 11, 'incidence')
    pivot = [next(j for j in range(16) if reduced[i, j]) for i in range(rank)]
    rows = []
    for j in reversed(range(16)):
        if j in pivot:
            continue
        z = [0]*16
        z[j] = 1
        for i, a in enumerate(pivot):
            z[a] = -reduced[i, j]
        rows.append(z)
    if fmpq_mat(bt.tolist()+rows).det() < 0:
        rows[-1] = [-x for x in rows[-1]]
    cycles = fmpq_mat(rows)
    check(cycles*incidence == fmpq_mat(5, 11), 'cycle basis')
    return incidence, cycles


def grounded(incidence, cycles, point):
    t = list(map(fmpq, point['resistances']))
    D = diag(t)
    U = (cycles*D*cycles.transpose()).det()
    check(U == fmpq(point['U']), 'Kirchhoff polynomial')
    rhs = fmpq_mat([[int(i == 8+j) for j in range(3)] for i in range(11)])
    gradients = D.inv()*incidence
    Y = gradients*(incidence.transpose()*gradients).inv()*rhs
    psi = [[cycles[r, e]*Y[e, j] for e in range(16)] for j in range(3) for r in range(5)]
    value = fmpq_mat([[1]*16]+psi).det()*U**5/sum(t)
    check(value == fmpq(point['complete_numerator']), 'signed grounded density')


def equations(edges, cycles):
    # The sign of the density is the edge permutation sign times
    # the determinant of the induced map on the five cycles cubed.
    rows = []
    for v in range(12):
        for j in range(3):
            row = [0]*49
            for e, (a, b) in enumerate(edges):
                row[3*e+j] = int(v == a)-int(v == b)
            row[-1] = int(v == 11)-int(v == 8+j)
            rows.append(row)
    G = nx.Graph(edges)
    gram_inv = (cycles*cycles.transpose()).inv()
    count = 0
    for p in nx.vf2pp_all_isomorphisms(G, G):
        count += 1
        edge_ids, directions = [], []
        T = fmpq_mat(16, 16)
        for e, (a, b) in enumerate(edges):
            pair = (p[a], p[b])
            d = 1 if pair in edges else -1
            image = edges.index(pair if d > 0 else pair[::-1])
            edge_ids.append(image)
            directions.append(d)
            T[e, image] = d
        A = cycles*T*cycles.transpose()*gram_inv
        check(A*cycles == cycles*T and abs(A.det()) == 1, 'cycle action')
        eps = int(T.det())*prod(directions)*int(A.det())**3
        # Test each original dipole in the transformed balanced frame.
        inverse = {v: u for u, v in p.items()}
        L = [[int(inverse[8+a] == 8+j)-int(inverse[8+a] == 11)
              for j in range(3)] for a in range(3)]
        scale = int(fmpq_mat(L).det())**5
        check(abs(scale) == 1, 'source action')
        for e, image in enumerate(edge_ids):
            for j in range(3):
                row = [0]*49
                row[3*e+j] = -eps*directions[e]
                for a in range(3):
                    row[3*image+a] += scale*L[a][j]
                if any(row):
                    # Use the same overall sign in each image frame so
                    # that repeated symmetry equations compare equally.
                    rows.append([scale*x for x in row])
    return rows, count


def verify(i, record, intervals):
    graph = CENSUS[i]
    check(record['index'] == i and graph == record['original'], 'original graph')
    check(graph['S0'] == [8, 9, 10, 11], 'source order')
    edges = list(map(tuple, graph['edges']))
    incidence, cycles = orientation(edges)
    check(len(record['density_checks']) == 2, 'grounded samples')
    for point in record['density_checks']:
        grounded(incidence, cycles, point)
    tensor = record['first_current_coefficients']
    check(len(tensor) == 16 and all(len(x) == 3 for x in tensor), 'shape')
    entries = [channels(x) for row in tensor for x in row]
    signs = Counter(sign(x, intervals) for x in entries)
    entries.append(channels(record['bare_coefficient']))
    linear, count = equations(edges, cycles)
    check(len(set(map(tuple, linear))) == record['relation_count'], 'distinct equations')
    check(fmpq_mat(linear).rank() == record['relation_rank'], 'relation rank')
    check(fmpq_mat(linear)*fmpq_mat(entries) == fmpq_mat(len(linear), 5), 'residual')
    # First fix the bare coefficient. Each archived independent value
    # must then add one pivot, leaving a unique 48-entry solution.
    linear.append([0]*48+[1])
    n = fmpq_mat(linear).rank()
    records = record['scalar_sums']
    check(len(records) == 50-n, 'number of independent integrals')
    for k, calculation in enumerate(records):
        slot = calculation['index']
        check((slot is None and k == 0 and calculation['pole'] == 8) or
              (k > 0 and 0 <= slot < 48 and calculation['pole'] == 9), 'slot or pole')
        check(channels(calculation['value']) == entries[48 if k == 0 else slot], 'stored slot')
        if slot is not None:
            linear.append([int(j == slot) for j in range(49)])
    check(fmpq_mat(linear).rank() == 49, 'incomplete reconstruction')
    return dict(index=i, automorphisms=count, independent=49-n, positive=signs[1],
                negative=signs[-1], zero=signs[0], bare_sign=sign(entries[-1], intervals))


def tree_flow(edges, edge, axis, chains):
    # In a tree, edge current is signed by the path from 8+axis to 11.
    # A tree omits at most one edge per chain. Normalize the omitted
    # resistance by the chain length and eliminate its first fraction.
    eid = {j: k for k, ch in enumerate(chains) for j in ch}
    terms = Counter()
    count = 0
    for missing in combinations([j for j in range(16) if j != edge], 5):
        H = nx.Graph()
        H.add_nodes_from(range(12))
        H.add_edges_from(e for j, e in enumerate(edges) if j not in missing)
        if not nx.is_connected(H):
            continue
        path = nx.shortest_path(H, 8+axis, 11)
        steps = list(zip(path, path[1:]))
        e = edges[edge]
        direction = int(e in steps)-int(e[::-1] in steps)
        if not direction:
            continue
        count += 1
        absent = sorted(eid[j] for j in missing)
        check(len(set(absent)) == 5, 'tree cuts a chain twice')
        powers = tuple(int(i in absent) for i in range(len(chains)))
        choices = []
        for j in missing:
            chain = chains[eid[j]]
            if j == chain[0]:
                choices.append([(None, 1)]+[(k, -1) for k in chain[1:]])
            else:
                choices.append([(j, 1)])
        for piece in product(*choices):
            slots = tuple(sorted(j for j, _ in piece if j is not None))
            terms[slots, powers] += direction*prod(s for _, s in piece)
    # The exact sum is affine in all the local fractions. Check this
    # directly before needing only first simplex moments of the bare form.
    grouped = defaultdict(dict)
    for (slots, powers), v in terms.items():
        if v:
            check(len(slots) <= 1, 'nonlinear tree flow')
            grouped[slots][powers] = fmpq(v)
    return grouped, count


def simplex(bare, chains, groups):
    from flint import fmpq_mpoly_ctx
    ctx = fmpq_mpoly_ctx.get(tuple('a%d' % j for j in range(len(chains))))
    factors = [factorial(j) for j in range(41)]
    eid = {j: k for k, ch in enumerate(chains) for j in ch}
    data = {key: {} for key in groups}
    for index in range(len(bare)):
        p = tuple(map(int, bare.monomial(index)))
        x = bare.coefficient(index)
        w = tuple(sum(p[j]+1 for j in ch) for ch in chains)
        scale = fmpq(prod(factors[k] for k in p), prod(factors[k-1] for k in w))
        key_bytes = bytes(w)
        for key, d in data.items():
            fraction = fmpq(p[key[0]]+1, w[eid[key[0]]]) if key else 1
            d[key_bytes] = d.get(key_bytes, 0)+x*scale*fraction
    value = ctx.constant(0)
    for key, tree in groups.items():
        values = data.pop(key)
        moments = ctx.from_dict({tuple(w): a for w, a in values.items() if a})
        del values
        value += moments*ctx.from_dict(tree)
    return value


def other_order(edges, weights, center):
    """Use one three-variable FLINT quotient for each exterior monomial.

    Keep each arm's opposite side in the same position. Combine all
    parallel edges in one Dirichlet integral after exact perimeter removal.
    The power vectors use Schwinger powers throughout.
    """
    from flint import fmpq_mpoly_ctx
    arms = [j for j, e in enumerate(edges) if center in e]
    check(len(arms) == 3, 'nontrivalent star')
    outside = [j for j in range(len(edges)) if j not in arms]
    neighbors = [sum(edges[j])-center for j in arms]
    sides = [tuple(sorted(w for w in neighbors if w != x)) for x in neighbors]
    order = [edges[j] for j in outside]+sides
    unique = sorted(set(order))
    bundles = [[j for j, y in enumerate(order) if x == y] for x in unique]
    merged = [ids for ids in bundles if len(ids) > 1]
    gamma = [0]+[factorial(j-1) for j in range(1, 10)]
    groups = defaultdict(dict)
    while weights:
        w, c = weights.popitem()
        n = sum(w[j] for j in arms)
        ext = bytes(w[j] for j in outside)
        groups[ext][tuple(n-w[j] for j in arms)] = c
    ctx = fmpq_mpoly_ctx.get(('x', 'y', 'z'))
    perimeter = sum(ctx.gens())
    factors, result = {}, {}
    while groups:
        ext, terms = groups.popitem()
        degree = sum(next(iter(terms)))
        check(all(sum(t) == degree for t in terms), 'inhomogeneous star group')
        exponent = 9-degree//2
        if exponent not in factors:
            factors[exponent] = perimeter**abs(exponent)
        numerator = ctx.from_dict(terms)
        if exponent < 0:
            transformed, rem = divmod(numerator, factors[exponent])
            check(not rem, 'non-polynomial star transform')
        else:
            transformed = numerator*factors[exponent]
        for p, value in transformed.terms():
            a = ext+bytes(map(int, p))
            check(0 < min(a) and max(a) < 9, 'triangle boundary')
            b = bytes(9-sum(9-a[j] for j in ids) for ids in bundles)
            check(min(b) > 0, 'parallel cut')
            for ids in merged:
                value *= fmpq(prod(gamma[9-a[j]] for j in ids),
                              gamma[sum(9-a[j] for j in ids)])
            result[b] = result.get(b, 0)+value
    for w in [w for w, c in result.items() if not c]:
        del result[w]
    return unique, result


def cuts(edges, weights):
    G = nx.Graph(edges)
    cond = []
    for n in range(3, len(G)):
        for subset in combinations(G, n):
            ids = [j for j, (a, b) in enumerate(edges) if a in subset and b in subset]
            loops = len(ids)-n+1
            if loops > 0 and nx.is_connected(G.subgraph(subset)):
                cond.append((ids, 9*loops))
    for w in weights:
        check(min(w) > 0 and max(w) < 9 and sum(w) == 9*(len(edges)+1-len(G)), 'degree')
        check(all(sum(w[j] for j in ids) > n for ids, n in cond), 'proper induced subgraph')


def wheel_sum(edges, weights):
    import wheel
    G = nx.Graph(edges)
    check(nx.is_isomorphic(G, nx.wheel_graph(6)), 'expected a five-spoke wheel')
    hub = next(v for v, d in G.degree if d == 5)
    G.remove_node(hub)
    rim = nx.cycle_basis(G)[0][::-1]
    order = [(hub, x) for x in rim]+list(zip(rim, rim[1:]+rim[:1]))
    groups = Counter()
    take = [edges.index(tuple(sorted(e))) for e in order]
    for w, a in weights.items():
        t = tuple(w[j] for j in take)
        hist, factor = wheel.indices(t[:5], t[5:], 9)
        groups[hist] += a*factor
    out = Counter()
    for h, v in groups.items():
        if v:
            for weight, c in wheel.period(9, h):
                out['1' if weight == 0 else 'z%d' % weight] += v*fmpq(str(c))
    return out, len(groups)


def table_sum(edges, weights):
    from operator import itemgetter
    dual = len(edges) == 9
    if dual:
        # Compute the dual edge order from the two adjacent faces.
        planar, embed = nx.check_planarity(nx.Graph(edges))
        check(planar, 'missing prism embedding')
        faces = {}
        for e in edges:
            for u, v in (e, e[::-1]):
                faces[u, v] = tuple(sorted(embed.traverse_face(u, v)))
        E = [(faces[a, b], faces[b, a]) for a, b in edges]
        path = BASE / 'assembly/tables/prism_q9.json'
    else:
        E = edges
        path = BASE / 'k5/tables/K5_q9.json'
    data = json.loads(path.read_text())
    labels = data['edges']
    lookup = {frozenset(e): j for j, e in enumerate(E)}
    orders = [itemgetter(*(lookup[frozenset((p[u], p[v]))] for u, v in labels))
              for p in nx.vf2pp_all_isomorphisms(nx.Graph(labels), nx.Graph(E))]
    check(len(orders) == (12 if dual else 120), 'table symmetries')
    groups = Counter()
    for w, a in weights.items():
        t = tuple(9-x for x in w) if dual else w
        groups[min(take(t) for take in orders)] += a
    count = len(groups)
    out = Counter()
    for row in data['values']:
        v = groups.pop(tuple(row[0]), 0)
        if v:
            for k, c in row[-1].items():
                out[k] += v*fmpq(c)
    check(not groups, 'missing scalar orbit')
    return out, count


def bare_input(record):
    from hashlib import sha256
    from types import SimpleNamespace
    from transport import Graph
    from minor import SparseEngine
    from bulk3_periods import current_minor
    from htk.treeflow import tree_flow as particular
    from htk.series import series_chains

    class BareMinor(SparseEngine):
        # Work on the integer numerator before the rational dictionary.
        def __init__(self):
            self.max_terms = 2000000

    graph = Graph(12, record['original']['edges'])
    tree = tuple(record['cycle_tree'])
    source = [[int(v == 8+i)-int(v == 11) for i in range(3)] for v in range(12)]
    affine = [[int(x) for x in row] for row in particular(graph, source, tree)]
    proxy = SimpleNamespace(C=graph.cycle_matrix(tree), n=5, N=16)
    raw = current_minor.numerator(proxy, source, affine, determinant=BareMinor()._determinant)
    digest = sha256(b'[')
    for j in reversed(range(len(raw))):
        if j+1 < len(raw):
            digest.update(b',')
        row = [list(map(int, raw.monomial(j))), str(raw.coefficient(j))]
        digest.update(json.dumps(row, separators=(',', ':')).encode())
    digest.update(b']')
    check(dict(terms=len(raw), sha256=digest.hexdigest()) == record['original_numerator'],
          'original numerator')
    return raw, series_chains(graph)


def blocks(poly, prefix):
    # Edges disjoint from all eliminated stars and their triangles keep
    # their powers throughout. Group along a leading subset to bound RAM.
    previous, part = None, {}
    for i in range(len(poly)):
        key = bytes(map(int, poly.monomial(i)))
        if previous is not None and key[:prefix] != previous:
            check(key[:prefix] < previous, 'order of monomials')
            yield part
            part = {}
        previous = key[:prefix]
        part[key] = poly.coefficient(i)
    if part:
        yield part


def direct(i, record, slot):
    sys.path[:0] = [str(STAR), str(BASE / 'cores')]
    check(0 <= slot < 48 and slot not in [r['index'] for r in record['scalar_sums']],
          'select a reconstructed entry')
    raw, chains = bare_input(record)
    centers = record['star_order']
    if tuple(centers) == (0, 4, 6):
        centers = (0, 6)  # stop on the larger wheel to test weight-seven cancellation
    original = nx.Graph(CENSUS[i]['edges'])
    protected = set(centers) | set(CENSUS[i]['S0'])
    check(len(centers) == len(set(centers)) and all(original.degree(v) == 3 and
          not (set(original[v]) & protected) for v in centers), 'invalid star order')

    def edge(ch):
        return tuple(sorted((ch.vertices[0], ch.vertices[-1])))

    G = nx.Graph(edge(ch) for ch in chains)
    affected = {tuple(sorted(pair)) for v in centers for pair in combinations(G[v], 2)}

    def moved(ch):
        return bool(set(edge(ch)) & set(centers)) or edge(ch) in affected

    chains = sorted(chains, key=moved)
    prefix = min(2, sum(not moved(ch) for ch in chains))
    initial_edges = [edge(ch) for ch in chains]
    chain_edges = [ch.edges for ch in chains]
    e, a = divmod(slot, 3)
    groups, trees = tree_flow(list(map(tuple, CENSUS[i]['edges'])), e, a, chain_edges)
    poly = simplex(raw, chain_edges, groups)
    del raw
    sizes = [len(poly)]+[0]*len(centers)
    terminal = {}
    for terms in blocks(poly, prefix):
        edges = initial_edges
        for j, v in enumerate(reversed(centers), 1):
            edges, terms = other_order(edges, terms, v)
            sizes[j] += len(terms)
        terminal.update(terms)
    check(len(terminal) == sizes[-1] and len(terminal), 'terminal blocks')
    del poly
    cuts(edges, terminal)
    by_wheel = len(set(x for edge in edges for x in edge)) == 6
    values, n = (wheel_sum if by_wheel else table_sum)(edges, terminal)
    result = {k: str(x) for k, x in sorted(values.items()) if x}
    check(result == record['first_current_coefficients'][e][a], ('current mismatch', i, slot, result))
    return dict(slot=slot, trees=trees, terms=sizes, groups=n, channels=result)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('indices', type=int, nargs='*')
    parser.add_argument('--current', type=int, help='Check the indicated slot (3*edge + source position)')
    parser.add_argument('--available', action='store_true', help='Report pending tensors during a partial replay')
    parser.add_argument('--sample', action='store_true', help='Compute the receipt slot on one graph')
    parser.add_argument('--check-receipt', action='store_true',
                        help='Compare the fast checks and saved channels without replaying the integrals')
    args = parser.parse_args()
    if args.check_receipt:
        if args.indices or args.sample or args.current is not None or args.available:
            parser.error('--check-receipt takes no other options')
        receipt = Path(__file__).with_name('2026-12-13-bulk3-currents.jsonl')
        rows = [json.loads(line) for line in receipt.read_text().splitlines()]
        check([row['index'] for row in rows] == list(SLOTS), 'receipt indices')
        saved = {row['index']: row for row in rows}
    if args.sample:
        if len(args.indices) != 1 or args.current is not None:
            parser.error('--sample requires exactly one graph and no --current')
        args.current = SLOTS[args.indices[0]]
    if args.current is not None and len(args.indices) != 1:
        parser.error('--current requires one graph index')
    intervals = bounds()
    for i in args.indices or SLOTS:
        path = STAR / f'graph_{i:03}.json'
        record = json.loads(path.read_text())
        if 'first_current_coefficients' not in record:
            check(args.available and args.current is None, ('not yet evaluated', i))
            print(json.dumps(dict(index=i, pending=True)))
            continue
        output = verify(i, record, intervals)
        if args.check_receipt:
            sample = saved[i].pop('direct')
            check(output == saved[i], ('receipt summary', i))
            e, a = divmod(SLOTS[i], 3)
            check(sample['slot'] == SLOTS[i] and
                  SLOTS[i] not in [r['index'] for r in record['scalar_sums']] and
                  sample['channels'] == record['first_current_coefficients'][e][a],
                  ('receipt current', i))
        if args.current is not None:
            output['direct'] = direct(i, record, args.current)
        print(json.dumps(output, sort_keys=True), flush=True)
