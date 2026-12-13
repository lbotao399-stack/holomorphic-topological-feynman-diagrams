"""Original-label tests and independent integrations on both remaining path families."""
import argparse
import importlib
import json
import sys
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path

import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix

import verify_20261213_bulk3_angular as first
from verify_20261213_bulk3_angular import check, digest

path = importlib.import_module('2026-12-13-path-bare')
TARGETS = {'V8_2':'V7_3', 'V8_3':'V7_2'}
DIRECT = (236,286,288,307)
CHARTS = ((1,4,3,7,2,6,9,11,13,8,10),(5,1,8,11,6,3,13,7,2,4,9))
SETTINGS = ((3,2,5,4,-2,1,6,0,0),(-1,-3,-2,7,4,3,-6,0,0))


def catalog():
    """Independent gap count by sizes of all reductions of the required vertex counts."""
    tables = first.CG
    original = json.loads((tables/'five-loop-completion/certificate.json').read_text())
    earlier = json.loads((tables/'bulk3-star/summary.json').read_text())
    bare = set(original['unresolved_bare_bulk3_indices'])-set(earlier['new_bare'])
    check(len(bare)==299,'old gap count')
    result = {}
    for i in sorted(bare):
        d = first.DATA[i]
        if d['core'] not in TARGETS:
            continue
        paths = first.chart(i)[0]
        graph = nx.Graph(paths.keys())
        check(nx.is_isomorphic(graph,nx.Graph(path.CORES[d['core']])),i)
        check(d['S0']==[8,9,10,11] and len(graph)==8,i)
        safe = [v for v in range(8) if all(len(p)==2 for e,p in paths.items() if v in e)]
        for cc in combinations(safe,1 if d['core']=='V8_2' else 2):
            if any(graph.has_edge(*e) for e in combinations(cc,2)):
                continue
            h = graph.copy()
            for v in cc:
                h.remove_node(v)
                h.add_edges_from(combinations(graph[v],2))
            if h.number_of_edges()==11:
                result.setdefault(i,[]).append(cc)
    check(Counter(first.DATA[i]['core'] for i in result)=={'V8_2':34,'V8_3':21},'route count')
    for i,cc in result.items():
        r = first.ROUTES['routes'][str(i)]
        check(r['bare_gap'] and tuple(r['centers']) in cc and r['core']==first.DATA[i]['core'],i)
        check_minors(r['core'],tuple(map(tuple,r['edges'])),tuple(r['target_slot']),r['trees'])
    for i in DIRECT:
        old = 'direct' if i==307 else 'bare'
        direct = json.loads((first.BULK/f'{old}_{i}.json').read_text())
        check(direct['index']==i and direct['bare_coefficient'],i)
        del result[i]
    check(len(result)==51,'net cases')
    return result


@cache
def check_minors(core,edges,slots,expected):
    target = path.CORES[TARGETS[core]]
    check(sorted(slots)==list(range(11)),slots)
    A = first.incidence(edges,sorted(set(sum(edges,()))))
    B = first.incidence([target[k] for k in slots],list(range(7)))
    trees = 0
    for c in combinations(range(11),len(A[0])):
        t = c if core=='V8_2' else [j for j in range(11) if j not in c]
        left = Matrix([A[j] for j in c]).det()**2
        right = Matrix([B[j] for j in t]).det()**2
        check(left==right,(core,c))
        trees += int(left)
    check(trees==expected,(trees,expected))


def original_value(i,route,times,solve):
    """Integrate the preimage directly in the sixteen original resistances."""
    paths,sides,fresh = first.chart(i)
    check(sorted(fresh)==list(map(tuple,route['edges'])) and sorted(fresh.values())==[1]*10+[2],i)
    duplicate, = [edge for edge,n in fresh.items() if n==2]
    direct = [e for e in paths if set(e).isdisjoint(sides)]
    edges = list(map(tuple,first.DATA[i]['edges']))
    t = dict(zip(sorted(fresh),map(Q,times),strict=True))
    val = Q(0)
    count = 0
    for u,mass in path.rule(0):
        available = {e:[a] for e,a in t.items()}
        available[duplicate] = [t[duplicate]/(1-u),t[duplicate]/u]
        chain = {e:available[e].pop() for e in direct}
        for v,es in sorted(sides.items()):
            lengths = first.inverse_star(*(available[e].pop() for e in es))
            for w,x in zip(sorted(set(sum(es,()))),lengths,strict=True):
                chain[tuple(sorted((v,w)))] = x
        check(set(chain)==set(paths) and not any(available.values()),'star edges')
        rules = [path.rule(len(p)-2) if len(p)>2 else [((Q(1),),Q(1))] for p in paths.values()]
        for nodes in product(*rules):
            lengths = {}
            weight = mass/(u*(1-u))
            for (e,p),(shares,w) in zip(paths.items(),nodes):
                weight *= w/prod(shares)
                for a,b,z in zip(p[:-1],p[1:],shares,strict=True):
                    lengths[tuple(sorted((a,b)))] = z*chain[e]
            val += weight*solve([lengths[e] for e in edges])[0]
            count += 1
    return val,count


def angular(rec,rows,setting):
    if rec['target']=='V7_2':
        return path.angular(rec,rows,setting)
    # Two separate stars centered on the terminal vertices 3 and 4.
    # Evaluate both after interchanging the origin and unit vertex.
    x,y,L,V,F,G,K,_,_ = map(Q,setting)
    ladder = path.ladder(x,y,L,V,F,G,K)
    scale = Q(-(x-y)**14,factorial(14)*rec['denominator'])
    val = Q(0)
    fac = tuple(factorial(j) for j in range(8))
    for alpha,c in rec['terms']:
        p = tuple(8-alpha[j] for j in (5,4,6,0,1,2,7,8,3,9,10))
        w = prod(fac[7-u] if j<3 else fac[u-1] for j,u in enumerate(p))
        val += (int(c)*w*ladder(*p[:5])
                *path.vertex(p[6],p[5],p[7],1-x,1-y,V,L,-F)
                *path.vertex(p[9],p[8],p[10],1-x,1-y,V,L,-F))
    letters = {'G':G,'K':K}
    plane = sum(Q(c)*x**a*y**b*(x-1)**j*(y-1)**d/(x-y)**r*F**n*L**s*V**t
                *prod(letters[l] for l in f) for a,j,b,d,r,n,s,t,f,c in rows)
    check(scale*val==plane,(setting,scale*val,plane))
    return str(plane)


def verify(i,directory):
    get = lambda suffix: json.loads((directory/f'{i}{suffix}.json').read_text())
    row = get('')
    header,rec = get('.scalar')
    plane = get('.plane')
    route = first.ROUTES['routes'][str(i)]
    core = route['core']
    check(row['route']==route and row['index']==i and all(row[k]==v for k,v in header.items()),i)
    check(TARGETS[core]==rec['target'] and rec['q']==8 and rec['denominator']>0,i)
    check(list(map(tuple,rec['core_edges']))==path.CORES[rec['target']],i)
    check(digest(rec)==row['scalar_sha256'] and row['scalar_terms']==len(rec['terms']),i)
    check(digest(sorted(plane))==row['plane_sha256'] and row['plane_rows']==len(plane),i)
    check(row['diagonal_terms']==0 and set(row['channels'])<=set(path.COLUMNS),i)
    solve = first.original(i)
    for p in row['density_checks']:
        t = list(map(Q,p['resistances']))
        check(solve(t)[0]*Q(p['U'])**8==prod(t)*Q(p['complete_numerator']),i)
    check(len(row['density_checks'])==2,i)
    faces = first.convergence(rec['core_edges'],8,rec['terms'])
    values = []
    counts = 0
    for times in CHARTS:
        observed,n = original_value(i,route,times,solve)
        expected = first.scalar(i,rec,times)
        check(observed==expected,(i,times,observed,expected))
        values.append(str(observed))
        counts += n
    check(any(Q(v) for v in values) or not rec['terms'],i)
    formal = [angular(rec,plane,pt) for pt in SETTINGS]
    return dict(index=i,core=core,scalar_terms=len(rec['terms']),plane_terms=len(plane),
                convergence_margin=faces['minimum'],determinants=counts,
                chart_values=values,plane_values=formal,channels=row['channels'],
                scalar_sha256=row['scalar_sha256'],plane_sha256=row['plane_sha256'])


def independent(table):
    pivots = []
    rows = []
    for item in table:
        v = [Q(item['channels'].get(k,0)) for k in path.COLUMNS]
        if Matrix(rows+[v]).rank()>len(rows):
            pivots.append(item['index'])
            rows.append(v)
    return dict(rows=pivots,rank=len(rows),determinant=str(Matrix(rows).det()) if len(rows)==5 else None)


def supports(table):
    result = {'all':independent(table)}
    for key in TARGETS:
        cases = [r for r in table if r['core']==key]
        singles = [r for r in cases if first.DATA[r['index']]['edges'][14:]==[[7,11],[10,11]]]
        evidence = dict(full=independent(cases),last_two=independent(singles))
        for k in (10,11):
            slots = [8,k,12,13,14,15]
            safe = {}
            for r in cases:
                i = r['index']
                edges = first.DATA[i]['edges']
                labels = [v for v in range(8,12)
                          if all(j in slots for j,e in enumerate(edges) if v in e)]
                if len(labels)>=3:
                    safe[i]=labels[:3]
            basis = independent([r for r in cases if r['index'] in safe])
            basis.update(slots=slots,vertices={str(i):safe[i] for i in basis['rows']})
            evidence[f'six_with_{k}'] = basis
        result[key] = evidence
    return result


def report(records,evidence):
    rows = sorted(records,key=lambda r:r['index'])
    ids = [r['index'] for r in rows]
    check(len(set(ids))==len(rows) and sorted(evidence)==ids,'batch inventory')
    receipts = []
    for r in rows:
        i = r['index']
        proof = evidence[i]
        check(proof['channels']==r['channels'],i)
        receipts.append([i,r['scalar_terms'],r['plane_terms'],r['determinants'],digest(r),
                         proof['orders'][0],proof['coefficients'],proof['witness_digest']])
    counts = Counter(r['core'] for r in rows)
    totals = {k:sum(r[k] for r in rows) for k in ('scalar_terms','plane_terms','determinants')}
    totals.update(euler_orders=sum(len(z['orders']) for z in evidence.values()),
                  euler_coefficients=sum(z['coefficients'] for z in evidence.values()))
    return dict(rows=len(ids),core_counts=counts,counts=totals,
                minimum_margin=min(r['convergence_margin'] for r in rows),
                chart_points=CHARTS,formal_settings=SETTINGS,
                receipt_columns=['index','scalar terms','plane terms','determinants','chart SHA-256',
                                 'lowest Laurent power','calibration coefficients','Euler SHA-256'],
                receipts=receipts,columns=path.COLUMNS,bases=supports(rows),
                channels={str(i):evidence[i]['channels'] for i in ids},
                intervals=path.distances(rows))



PAIRS = tuple(combinations(range(8,12),2))
DIPOLES = tuple(tuple(int(i==a)-int(i==b) for i in range(8,12)) for a,b in PAIRS)
DIRECTIONS = DIPOLES+tuple(tuple(1 if i in (8,a) else -1 for i in range(8,12)) for a in range(9,12))
FRAMES = tuple(k for k in combinations(range(9),3)
               if Matrix([list(DIRECTIONS[j][:3]) for j in k]).det())
TREES = tuple(sum(1<<j for j in k) for k in FRAMES if max(k)<6)


def separation(edges,kept):
    # Keep exactly the unconstrained edges in this connectivity test.
    parent = list(range(12))
    def component(a):
        while parent[a]!=a:
            a=parent[a]
        return a
    for j in kept:
        x,y=edges[j]
        parent[component(x)]=component(y)
    block = [component(i) for i in range(8,12)]
    return sum(1<<j for j,(a,b) in enumerate(PAIRS) if block[a-8]!=block[b-8])


@cache
def admitted(mask):
    cells = {tuple(v-8 for v in range(8,12)
                   if v==u or not mask>>PAIRS.index(tuple(sorted((u,v))))&1)
             for u in range(8,12)}
    return {j for j,d in enumerate(DIRECTIONS) if any(sum(d[v] for v in cell) for cell in cells)}


def lower_test(ids,size):
    worst = {}
    graphs = [first.DATA[i]['edges'] for i in ids]
    for rest in combinations(range(16),16-size):
        histogram = Counter(separation(g,rest) for g in graphs)
        worst[rest] = min(sum(n for m,n in histogram.items() if m&tree==tree) for tree in TREES)
    return worst


def frame_bases(records,slots):
    rest = sorted(set(range(16))-set(slots))
    valid = {r['index']:admitted(separation(first.DATA[r['index']]['edges'],rest)) for r in records}
    bins = {}
    for j,frame in enumerate(FRAMES):
        chosen = [r for r in records if valid[r['index']].issuperset(frame)]
        basis = independent(chosen)
        check(basis['rank']==5,('frame',slots,frame,basis))
        key = tuple(basis['rows'])
        bins.setdefault(key,dict(basis,frames=[]))['frames'].append(j)
    return list(bins.values())


def adaptive(routes):
    check(len(FRAMES)==68 and len(TREES)==16,'frames')
    records = {k:list(v) for k,v in routes.items()}
    six = (8,10,12,13,14,15)
    five = (4,6,8,12,15)
    result = dict(directions=DIRECTIONS,frames=FRAMES,lower={},upper={})
    for size,slots in ((6,six),(5,five)):
        if size==5:
            for i in DIRECT:
                old = 'direct' if i==307 else 'bare'
                d=json.loads((first.BULK/f'{old}_{i}.json').read_text())
                check(first.DATA[i]['edges']==d['original']['edges'],i)
                records[first.DATA[i]['core']].append(dict(index=i,channels=d['bare_coefficient']))
        buckets = {k:sorted(table,key=lambda t:t['index']) for k,table in records.items()}
        result['upper'][str(size)] = dict(slots=slots,tests={k:frame_bases(v,slots) for k,v in buckets.items()})
        lower = {k:lower_test([r['index'] for r in buckets[k]],size-1) for k in TARGETS}
        accepted = {k:sorted(r for r,v in d.items() if v>=5) for k,d in lower.items()}
        check(not set.intersection(*(set(q) for q in accepted.values())),('shared support',size))
        result['lower'][str(size-1)] = {k:dict(worst_histogram=Counter(v.values()),
                                                eligible=len(accepted[k]),eligible_sha256=digest(accepted[k]))
                                           for k,v in lower.items()}
    return result


def archive_support():
    groups = {'V8_1':[],'V8_2':[],'V8_3':[]}
    for file in ('2026-12-13-path-bare.json','2026-12-13-more-bare.json'):
        data = json.loads(Path(__file__).with_name(file).read_text())
        for index,values in data['channels'].items():
            i = int(index)
            check(set(values)<=set(path.COLUMNS),i)
            groups[first.DATA[i]['core']].append(dict(index=i,channels=values))
    check([len(v) for v in groups.values()]==[117,33,18],'row counts')
    indices = [r['index'] for items in groups.values() for r in items]
    check(len(set(indices))==168 and not set(indices).intersection(DIRECT),'duplicate')
    return adaptive(groups)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support',action='store_true',help='Support check from the two review receipts')
    parser.add_argument('directory',type=Path,nargs='?',help='Output of path_bare.py --other')
    parser.add_argument('indices',nargs='*',type=int,help='Optional subset of the 51 indices')
    args = parser.parse_args()
    if args.support:
        check(not args.directory and not args.indices,'Support check takes no directory')
        print(json.dumps(archive_support(),sort_keys=True,indent=1))
        return
    if not args.directory:
        parser.error('Supply a checkpoint directory or --support')
    all_cases = catalog()
    ids = sorted(args.indices or all_cases)
    check(len(ids)==len(set(ids)) and set(ids)<=all_cases.keys(),'Unknown or repeated index')
    bank = first.calibrate()
    records = []
    evidence = {}
    for i in ids:
        row = verify(i,args.directory)
        plane = json.loads((args.directory/f'{i}.plane.json').read_text())
        check(digest(sorted(plane))==row['plane_sha256'],i)
        evidence[i] = path.euler(bank,plane,row)
        records.append(row)
        print(i,evidence[i]['orders'],file=sys.stderr,flush=True)
    print(json.dumps(report(records,evidence),sort_keys=True,indent=1))


if __name__=='__main__':
    main()
