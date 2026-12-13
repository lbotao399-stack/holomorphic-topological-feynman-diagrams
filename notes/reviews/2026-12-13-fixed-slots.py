"""Fixed-slot witnesses from cut enumeration and independent matrix inversion."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from math import prod, factorial
import sys
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CIRCUIT = ROOT/'explore/circuit-general'
WA = CIRCUIT/'bulk3-angular/wagner'
SLOTS = (8, 10, 12, 13, 14, 15)
GROUPS = ((97,98,100,102,109), (206,208,209,211,212),
          (279,280,283,285,287), (320,325,326,327,328))
COLUMNS = ('1','z3','z5','z3*z3','z7')
GRAPHS = json.loads((CIRCUIT/'fiveloop/enum_d3.json').read_text())['bulk3']


def mask(indices):
    return sum(1 << i for i in indices)


def cuts(graph, terminals=3):
    """List all isolating sets on the vertex side. No edge-deletion traversal."""
    edges = graph['edges']
    assert graph['nv'] == 12 and len(edges) == 16 and graph['S0'] == [8,9,10,11]
    stars = [mask(i for i,e in enumerate(edges) if v in e) for v in range(12)]
    res = [0]
    for v in range(8):
        res += [m ^ stars[v] for m in res]
    for source in range(8,8+terminals):
        # First eight indicator bits are an arbitrary subset of unmarked sites.
        yield [(m ^ stars[source], subset | 1 << source) for subset,m in enumerate(res)]


def covers(table, size):
    # Every candidate set that contains one of the isolating cuts.
    result = None
    for group in table:
        covered = set()
        for c,_ in group:
            left = size-c.bit_count()
            if left < 0:
                continue
            options = [1 << j for j in range(16) if not c >> j & 1]
            for extra in combinations(options, left):
                covered.add(c + sum(extra))
        result = covered if result is None else result & covered
    return result


def recovery(graph, table):
    allowed = mask(SLOTS)
    full = []
    for s,group in enumerate(table,8):
        count, _, used = min((m.bit_count(),m,vertices)
                             for m,vertices in group if m | allowed == allowed)
        row = [((used>>i)&1) - ((used>>j)&1) for i,j in graph['edges']]
        assert all(c == 0 or i in SLOTS for i,c in enumerate(row))
        assert sum(abs(c) for c in row) == count
        assert used>>8 == 1 << (s-8)
        full.append([row[i] for i in SLOTS])
    return full


def inverse(matrix):
    n = len(matrix)
    rows = [vec[:] + [F(i==j) for j in range(n)] for i,vec in enumerate(matrix)]
    det = F(1)
    for col in range(n):
        nonzero = next(j for j in range(col,n) if rows[j][col])
        if nonzero != col:
            rows[nonzero], rows[col] = rows[col], rows[nonzero]
            det *= -1
        pivot = rows[col][col]
        det *= pivot
        rows[col] = [v/pivot for v in rows[col]]
        for i in range(n):
            if i != col:
                rows[i] = [v-rows[i][col]*z for v,z in zip(rows[i],rows[col])]
    inv = [r[n:] for r in rows]
    for i,j in permutations(range(n),2):
        assert sum(inv[i][k]*matrix[k][j] for k in range(n)) == 0
    assert all(sum(inv[i][k]*matrix[k][i] for k in range(n)) == 1 for i in range(n))
    return {'det':str(det),'inverse':[list(map(str,row)) for row in inv]}


def channels():
    rows = {}
    for label in ('path-bare','more-bare'):
        rec = json.loads((HERE/f'2026-12-13-{label}.json').read_text())
        rows.update({int(i):d for i,d in rec['channels'].items()})
    for i in GROUPS[-1]:
        graph = json.loads((WA/f'{i}.json').read_text())
        assert i == graph['index']
        assert graph['integral']['diagonal_terms'] == 0
        # Scalar assembly of the two ungrouped sectors as a separate check.
        total = {}
        for key in ('two_point','plane_channels'):
            for label,v in graph[key].items():
                total[label] = total.get(label,F())+F(v)
        assert {k:str(v) for k,v in total.items() if v} == graph['channels']
        rows[i] = graph['channels']
    return rows


def verify():
    weights = channels()
    info = {}
    common, good = {}, {}
    counts = Counter()
    for size in (5,6):
        common[size] = set(mask(j) for j in combinations(range(16),size))
        good[size] = [Counter() for _ in range(4)]
    for graph in GRAPHS:
        index = graph['index']
        assert graph == GRAPHS[index]
        if graph['core'] not in ('V8_1','V8_2','V8_3','V8_4'):
            continue
        family = int(graph['core'][-1])-1
        counts[graph['core']] += 1
        table = tuple(cuts(graph))
        for size in (5,6):
            accepted = covers(table, size)
            good[size][family].update(accepted)
            if index in GROUPS[family]:
                common[size] &= accepted
        if index in GROUPS[family]:
            info[index] = recovery(graph,table)
            assert not set(weights[index])-set(COLUMNS)
    assert len(info) == 20
    profiles = {}
    for size in (5,6):
        allm = [mask(j) for j in combinations(range(16),size)]
        rows = [[v[b] for v in good[size]] for b in allm]
        profiles[size] = {
            'tested':len(rows),
            'family_sets_with_five':[sum(d>=5 for d in r) for r in zip(*rows)],
            'both_last_with_five':sum(min(r[2:])>=5 for r in rows),
            'all_with_five':sum(min(r)>=5 for r in rows),
            'best_minimum_last_two':max(min(r[2:]) for r in rows),
            'fixed_witness_supports':[[i for i in range(16) if m>>i&1] for m in sorted(common[size])],
            'counts_sha256':sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()}
    assert not common[5] and mask(SLOTS) in common[6]
    assert profiles[5]['both_last_with_five'] == 0
    tables = {}
    for i,g in enumerate(GROUPS,1):
        matrix = [[F(weights[j].get(c,0)) for c in COLUMNS] for j in g]
        tables['V8_'+str(i)] = {'indices':g, **inverse(matrix)}
    archived = json.loads((WA/'fixed_slots.json').read_text())
    assert archived['slots'] == list(SLOTS) and archived['columns'] == list(COLUMNS)
    assert len(archived['obstruction']['survivors']) == profiles[5]['family_sets_with_five'][3]
    for case in archived['obstruction']['survivors']:
        for family in (3,4):
            assert good[5][family-1][mask(case['slots'])] == case[f'V8_{family}']
    for label, table in tables.items():
        family = archived['families'][label]
        assert family['inverse'] == table['inverse']
        assert family['determinant'] == table['det']
        assert family['indices'] == list(table['indices'])
        for idx in table['indices']:
            rows = family['flux'][str(idx)]
            g = GRAPHS[idx]
            for row,options in zip(rows,cuts(g,4),strict=True):
                support = mask(i for i,c in zip(SLOTS,row,strict=True) if c)
                assert any(used == support and row == [((part>>a)&1)-((part>>b)&1)
                           for a,b in (g['edges'][i] for i in SLOTS)] for used,part in options)
    return {'currents':info, 'oriented_slots':SLOTS, 'columns':COLUMNS, 'coefficients':tables,
            'profiles':profiles,'historical_counts':counts,
            'good_graphs_on_SLOTS':[r[mask(SLOTS)] for r in good[6]]}


def partitions(folder):
    # Use the production selector, but reconstruct each possible selected term
    # by direct completion of the full graph rather than the seed functions.
    sys.path.insert(0,str(WA))
    from partition import allocations
    records = {}
    for i in (327,328):
        target = json.loads((WA/f'{i}.json').read_text())
        row, rec = json.loads((folder/f'{i}.scalar.json').read_text())
        digest = sha256(json.dumps(rec,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        assert digest == row['scalar_sha256'] == target['scalar_sha256']
        assert row['index'] == target['index'] == i and rec['denominator'] == target['denominator']
        edges = [tuple(sorted(e)) for e in rec['core_edges']]
        old = sorted(set(sum(edges, ())))
        vs = [-1]+old
        assert len(old) == 6 and -1 not in old and len(edges) == 11
        chart = target['charts']
        blocks = []
        for hubs,c,x,y in chart:
            assert sorted([*hubs,c,x,y]) == old
            assert sum(1 for e in edges if set(e) <= {c,x,y}) == 1
            assert tuple(sorted((x,y))) in edges
            blocks.append(set(hubs))
        assert not blocks[0]&blocks[1]
        margin = 100
        cases = 0
        possible = Counter()
        witness = {}
        for (z,w), (alpha,coef) in zip(allocations(rec,witness), rec['terms'], strict=True):
            p = dict.fromkeys(combinations(vs,2),0)
            for e,a in zip(edges,alpha,strict=True):
                p[e] = 8-a
            assert sum(p.values()) == 40
            assert w == int(coef)*prod(factorial(p[e]-1) for e in edges)
            for v in old:
                p[-1,v] = 16-sum(a for e,a in p.items() if v in e)
            assert all(sum(a for e,a in p.items() if v in e) == 16 for v in vs)
            for size in range(2,6):
                for subset in combinations(vs,size):
                    slack = 8*(size-1)-sum(p[e] for e in combinations(subset,2))
                    assert slack > 0
                    margin = min(margin,slack)
                    cases += 1
            def edge(a,b):
                return p[min(a,b),max(a,b)]
            acceptable = []
            charges = []
            for j,(hubs,c,x,y) in enumerate(chart):
                anchors = [*hubs,-1]
                fields = tuple(tuple(edge(v,a) for a in anchors) for v in (x,y,c))
                fixed = tuple(edge(a,b) for a,b in combinations(anchors,2))
                charge = p[-1,x]+p[-1,y]
                charges.append(charge)
                if charge >= 0:
                    acceptable.append((j,(*fields,fixed,edge(x,y))))
            assert sum(charges) == 16-sum(p[-1,ch[1]] for ch in chart)
            assert any(z == r for _,r in acceptable)
            possible[''.join(str(j) for j,_ in acceptable)] += 1
        assert json.loads(json.dumps(witness)) == {key:target[key] for key in ('charts','allocation')}
        assert len(rec['terms']) == target['scalar_terms']
        records[i] = {'terms':len(rec['terms']), 'cuts':cases, 'minimum_margin':margin,
                      'eligible_charts':possible,'used_charts':target['allocation'],
                      'source_sha256':digest}
    return records


if __name__ == '__main__':
    if len(sys.argv) == 1:
        answer = verify()
    else:
        assert len(sys.argv) == 3 and sys.argv[1] == '--partition'
        answer = partitions(Path(sys.argv[2]))
    print(json.dumps(answer,indent=2))
