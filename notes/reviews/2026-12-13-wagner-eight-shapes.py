"""Independent six-vertex completions and termwise checks of the chart choice."""
import argparse
from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import combinations
import json
from math import factorial, prod
from pathlib import Path

from flint import fmpq as Q

eight = import_module('2026-12-13-wagner-eight')
base = eight.audit.base
check,digest = base.check,base.digest
import calculate
import partition
import scalar


def topology(edges):
    """The complement on six vertices must be two disjoint paths of length two."""
    V = sorted(set(sum(map(tuple,edges),())))
    check(len(V)==6 and max(V)<8 and len(edges)==11,'Finite support')
    missing = set(combinations(V,2))-set(map(tuple,edges))
    check(len(missing)==4,'Missing edges')
    adj = {v:{j for edge in missing if v in edge for j in edge if j!=v} for v in V}
    middle = {v for v in adj if len(adj[v])==2}
    check(len(middle)==2 and set().union(*(adj[v] for v in middle))==set(V)-middle,
          'Complement paths')
    return V,adj,middle


def table():
    cases = {i:t for i,t in scalar.catalog().items() if len(t['edges'])==11}
    types = Counter()
    for i,t in cases.items():
        V,adj,middle = topology(t['edges'])
        # Undo each bivalent path, then replace each trivalent star by its triangle.
        paths = base.first.chart(i)[0]
        edges = set(paths)
        for z in t['centers']:
            incident = {e for e in edges if z in e}
            neighbors = sorted(set(sum(incident,()))-{z})
            check(len(neighbors)==3 and all(len(paths[e])==2 for e in incident),i)
            edges.difference_update(incident)
            edges.update(combinations(neighbors,2))
        check(sorted(edges)==list(map(tuple,t['edges'])),i)
        types[eight.DATA[i]['core']] += 1
    check(types=={'V8_2':8,'V8_4':31},'Eleven-edge count')
    return types


def rebuild(i,record,proof):
    edges = list(map(tuple,record['core_edges']))
    V,adj,middle = topology(edges)
    changing = 'charts' in proof
    charts = proof['charts'] if changing else [
        [proof['anchors'],proof['spectator'],*proof['pair']]]
    for anchors,t,x,y in charts:
        check(t in middle and {x,y}==adj[t] and set(anchors)==set(V)-{t,x,y},i)
    if changing:
        check({c[1] for c in charts}==middle,i)
        production = partition.allocations(record,{})
    else:
        production = calculate.seeds(record,charts[0])
    stats,minimum = Counter(),16
    pair_margin,triple_margin = 8,16
    witness = sha256()
    for (alpha,coefficient),actual in zip(record['terms'],production,strict=True):
        # Use 8 as the seventh vertex at infinity. The six finite labels are below 8.
        z = {e:8-k for e,k in zip(edges,alpha,strict=True)}
        check(min(z.values())>0 and sum(z.values())==40,i)
        weight = int(coefficient)*prod(factorial(k-1) for k in z.values())
        degrees = {j:sum(k for e,k in z.items() if j in e) for j in V}
        z.update({(j,8):16-degrees[j] for j in V})
        def edge(x,y):
            return z.get((min(x,y),max(x,y)),0)
        check(all(sum(edge(j,k) for k in V+[8])==16 for j in V+[8]),i)
        pair_margin = min(pair_margin,8-max(z.values()))
        triple_margin = min(triple_margin,
                            16-max(edge(x,y)+edge(y,w)+edge(w,x)
                                   for x,y,w in combinations(V+[8],3)))
        check(min(pair_margin,triple_margin)>0,i)
        totals = {t:sum(edge(j,8) for j in adj[t]) for t in middle}
        check(sum(totals.values())==16-sum(edge(t,8) for t in middle)>=2,i)
        minimum = min(minimum,sum(totals.values()))
        def key(chart):
            _,t,x,y = chart
            p,q = edge(x,8),edge(y,8)
            return (totals[t]<0,edge(t,8)<=0,p*q!=0,min(p,q)<0,edge(x,y))
        index = min(range(len(charts)),key=lambda k:key(charts[k]))
        finite,t,x,y = charts[index]
        if changing:
            stats['chart_'+str(index)] += 1
            stats['forced_'+str(index)] += int(key(charts[1-index])[0])
            stats['nonpositive_spectator'] += int(edge(t,8)<=0)
            check(totals[t]>=0,i)
        anchors = finite+[8]
        vectors = tuple(tuple(edge(j,k) for k in anchors) for j in (x,y,t))
        distances = tuple(edge(j,k) for j,k in combinations(anchors,2))
        observed = vectors+(distances,edge(x,y)),weight
        check(observed==actual,i)
        witness.update((str((index,observed))+'\n').encode())
    if changing:
        check(dict(stats,minimum=minimum)==proof['allocation'],i)
    return dict(index=i,terms=len(record['terms']),pair_margin=pair_margin,
                triple_margin=triple_margin,minimum_sum=minimum,
                allocations=dict(stats),signed_rows_sha256=witness.hexdigest())


def compare(i,archive,review):
    def read(kind):
        return json.loads((archive/f'{i}.{kind}.json').read_text())
    header,record = read('scalar')
    proof = read('wagner')
    check(proof==json.loads((base.WAGNER/f'{i}.json').read_text()),i)
    check(digest(record)==proof['scalar_sha256']==header['scalar_sha256'],i)
    check(len(record['terms'])==proof['scalar_terms'],i)
    stream = sha256()
    with (archive/f'{i}.terms.jsonl').open('rb') as handle:
        for chunk in iter(lambda:handle.read(2**20),b''):
            stream.update(chunk)
    check(stream.hexdigest()==proof['terminal_sha256'],i)
    plane,products = read('plane'),read('products')
    check(plane[:len(products)]==products and digest(sorted(plane))==proof['plane_sha256'],i)
    check(digest(sorted(products))==proof['products_sha256'],i)
    check(digest(sorted(plane[len(products):]))==proof['endpoint_plane_sha256'],i)
    check(digest(read('path'))==proof['endpoint_sha256'],i)
    channels = Counter()
    for name in ('products','endpoints','two_point'):
        channels.update({k:Q(v) for k,v in review[name]['channels'].items()})
    check({k:str(v) for k,v in channels.items() if v}==proof['channels'],i)
    return rebuild(i,record,proof)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    target = parser.parse_args().archive
    saved = Path(__file__).with_name('2026-12-13-wagner-eight.json')
    rows = json.loads(saved.read_text())['rows']
    check([r['index'] for r in rows]==list(eight.CASES),'Review set')
    cases = [compare(r['index'],target,r) for r in rows]
    total = sum(x['terms'] for x in cases)
    result = dict(eleven_edge_shapes=table(),scalar_terms=total,cases=cases,
                  pairs=21*total,triples=35*total)
    print(json.dumps(result,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
