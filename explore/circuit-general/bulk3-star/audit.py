"""Check case inventory, original source relations, and alternative bare receipts."""
from fractions import Fraction
from hashlib import sha256
import json
from itertools import combinations
from math import comb

import networkx as nx

from solve import BASE, HERE, ROWS, STARS, W4, W5, PRISM_DUAL, CurrentRelations, check


def decode(value):
    check(set(value) <= {'1','z3','z5','z7','z3*z3'}, 'Unexpected period channel')
    return {w:Fraction(c) for w,c in value.items()}


def available_routes(indices):
    # Exhaust precisely the original nonadjacent, source-free stars
    # after chain suppression, allowing parallel mergers after each.
    missing = nx.complete_graph(5)
    missing.remove_edge(0,1)
    templates = {'W4':nx.wheel_graph(5), 'W5':nx.wheel_graph(6),
                 'dual_prism':missing, 'K5':nx.complete_graph(5)}
    found = {}
    for i in sorted(indices):
        row = ROWS[i]
        graph = nx.Graph(row['edges'])
        allowed = [v for v in range(8) if not set(graph[v]) & set(row['S0'])]
        for source in row['S0']:
            left,right = graph[source]
            check(not graph.has_edge(left,right), 'Unexpected parallel source chain')
            graph.remove_node(source)
            graph.add_edge(left,right)
        for size in (2,3):
            for centers in combinations(allowed,size):
                if any(graph.has_edge(u,v) for u,v in combinations(centers,2)):
                    continue
                terminal = graph.copy()
                for v in centers:
                    terminal.add_edges_from(combinations(terminal[v],2))
                    terminal.remove_node(v)
                for label,target in templates.items():
                    if nx.is_isomorphic(terminal,target):
                        found.setdefault(i,[]).append((label,centers))
    check(set(found)==set(STARS), 'Star route inventory changed')
    for i in found:
        terminal = 'W4' if i in W4 else 'W5' if i in W5 else 'dual_prism' if i in PRISM_DUAL else 'K5'
        check((terminal,STARS[i]) in found[i], 'Chosen terminal is not certified')
    return found


def zeta_interval(s):
    partial = sum(Fraction((-1)**j * comb(k,j), (2**(k+1))*(j+1)**s)
                  for k in range(96) for j in range(k+1))
    factor = 1-Fraction(1,2**(s-1))
    return partial/factor, (partial+Fraction(1,2**96))/factor


def separated(value,bounds):
    if not value:
        return [0,0]
    low = high = Fraction()
    for label,c in value.items():
        a,b = bounds[label]
        low += min(c*a,c*b)
        high += max(c*a,c*b)
    endpoints = [low*2**80//1, -((-high*2**80)//1)]
    check(endpoints[0]*endpoints[1]>0, 'A coefficient has not been separated from zero')
    return endpoints


def audit():
    old = json.loads((BASE/'five-loop-completion/certificate.json').read_text())
    bare_gaps = set(old['unresolved_bare_bulk3_indices'])
    first_gaps = set(old['unresolved_first_current_bulk3_indices']) - set(range(14,46))
    check((len(ROWS),len(bare_gaps),len(first_gaps))==(410,318,341), 'Unexpected previous coverage')
    check(first_gaps == set(range(69,410)), 'Wrong first-current baseline')
    routes = available_routes(first_gaps)
    bounds = {f'z{s}':zeta_interval(s) for s in (3,5,7)}
    bounds['1'] = (Fraction(1),Fraction(1))
    bounds['z3*z3'] = tuple(x*x for x in bounds['z3'])
    bare_intervals = {}
    nonzero_current_entries = 0
    witnesses = {}
    controls = [json.loads(s) for s in (HERE/'review.jsonl').read_text().splitlines()]
    reviewed = {c['index']:c for c in controls}
    check(len(controls)==len(reviewed), 'Repeated review')
    completed = []
    tensors = []
    scalars = rows = divisions = 0
    hashes = {}
    for path in sorted(HERE.glob('graph_*.json')):
        case = json.loads(path.read_text())
        i = case['index']
        check(path.name==f'graph_{i:03}.json' and i in first_gaps and i in STARS, 'Unexpected case')
        check(case['original']==ROWS[i] and ROWS[i]['index']==i, 'Wrong original census row')
        check(tuple(case['star_order'])==STARS[i], 'Wrong stars')
        for e in ROWS[i]['edges']:
            check(len(set(e) & set(STARS[i])) < 2, 'Eliminated stars are adjacent')
            if set(e) & set(STARS[i]):
                check(max(e)<8, 'A star carries a bivalent source')
        check(len(case['density_checks'])==2, 'Missing original controls')
        check(case['bare_coefficient']==reviewed[i]['bare_coefficient'], 'Bare value disagrees')
        expected_route = [6,0] if i in W4 else list(reversed(STARS[i]))
        check(reviewed[i]['route']==expected_route, 'Wrong review route')
        bare = decode(case['bare_coefficient'])
        check(i in bare_gaps or not bare, 'Wrong previous signed zero')
        bare_intervals[i] = separated(bare,bounds)
        completed.append(i)
        records = case['scalar_sums']
        check(records[0]['value']==case['bare_coefficient'] and records[0]['index'] is None,
              'Wrong bare scalar')
        for r in records:
            check(r['pole']==8+int(r['index'] is not None), 'Wrong denominator power')
            check(tuple(s['vertex'] for s in r['steps'])==STARS[i], 'Unexpected star route')
            for step in r['steps']:
                counts = step['perimeter_exponents']
                check(sum(counts.values())==step['input'], 'Wrong homogeneous grouping')
                divisions += sum(v for k,v in counts.items() if int(k)<0)
        if 'first_current_coefficients' in case:
            relations = CurrentRelations(ROWS[i])
            check([s['index'] for s in records[1:]]==relations.free, 'Missing free coefficient')
            independent = {s['index']:decode(s['value']) for s in records[1:]}
            matrix = [[decode(x) for x in row] for row in case['first_current_coefficients']]
            check(len(matrix)==16 and all(len(r)==3 for r in matrix), 'Incomplete tensor')
            check(matrix==relations.reconstruct(bare,independent), 'Wrong current reconstruction')
            relations.check(bare,matrix)
            check(len(relations.rows)==case['relation_count'] and relations.rank==case['relation_rank'],
                  'Wrong relation metadata')
            valid = [(e,j,separated(x,bounds)) for e,r in enumerate(matrix)
                     for j,x in enumerate(r) if x]
            check(valid, 'Entire first-current tensor vanished')
            nonzero_current_entries += len(valid)
            if not bare:
                witnesses[i] = dict(edge=valid[0][0],source_position=valid[0][1],
                                    interval=valid[0][2])
            tensors.append(i)
            scalars += len(independent)
            rows += len(relations.rows)
        else:
            check(len(records)==1, 'Unexpected partial tensor')
        hashes[path.name] = sha256(path.read_bytes()).hexdigest()
    check(completed and set(completed)==set(reviewed), 'Missing or extra independent review')
    intervals = sorted(sorted(map(abs,b)) for b in bare_intervals.values() if b != [0,0])
    check(all(a[1]<b[0] for a,b in zip(intervals,intervals[1:])), 'Overlapping absolute bare values')
    return dict(allowed_star_routes=len(routes), without_direct_record=sorted(set(routes)-set(completed)),
                checked_bare=completed, new_bare=sorted(set(completed)&bare_gaps),
                previous_signed_zero_controls=sorted(set(completed)-bare_gaps),
                new_first_currents=tensors, first_current_entries=48*len(tensors),
                independent_first_current_integrals=scalars, checked_source_and_symmetry_rows=rows,
                monomials_in_negative_perimeter_groups=divisions,
                complete_bare_count=410-len(bare_gaps-set(completed)),
                complete_first_current_count=410-len(first_gaps-set(tensors)),
                bare_remaining=len(bare_gaps-set(completed)),
                first_current_remaining=len(first_gaps-set(tensors)),
                interval_denominator=2**80, bare_numerator_intervals=bare_intervals,
                separated_nonzero_current_entries=nonzero_current_entries,
                current_witnesses_on_bare_zeros=witnesses,
                sha256=hashes)


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
