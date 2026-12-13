"""Enumerate the unresolved bulk3 routes with explicit slot transport.

Print the complete JSON receipt, including all routable and residual indices.
Slots are zero-based. A permutation lists the target position edge of each
terminal edge. A complementary map uses the complement in Schwinger powers.
"""
from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import factorial, prod
from pathlib import Path

import networkx as nx

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ROWS = json.loads((BASE/'fiveloop/enum_d3.json').read_text())['bulk3']
SKEL = {v['name']:tuple(map(tuple,v['edges']))
        for v in json.loads((BASE/'fiveloop/skel5.json').read_text())}
TARGETS = {
    'V8_1': ('dual_path', True,
            tuple(e for e in combinations(range(6),2) if e not in ((0,4),(0,5),(1,5)))),
    'V8_2': ('V7_3',False,SKEL['V7_3']),
    'V8_3': ('V7_2',True,SKEL['V7_2']),
}


def gaps():
    old = json.loads((BASE/'five-loop-completion/certificate.json').read_text())
    extra = json.loads((BASE/'bulk3-star/summary.json').read_text())
    bare = set(old['unresolved_bare_bulk3_indices'])-set(extra['new_bare'])
    currents = (set(old['unresolved_first_current_bulk3_indices'])
                -set(range(14,46))-set(extra['new_first_currents']))
    assert bare <= currents and (len(bare),len(currents)) == (299,319)
    return bare,currents


def suppress(row):
    graph = nx.Graph(row['edges'])
    assert row['S0']==[8,9,10,11] and row['nv']==12 and len(row['edges'])==16
    safe = [v for v in range(8) if all(x<8 for x in graph[v])]
    for source in row['S0']:
        a,b = graph[source]
        assert a!=b and not graph.has_edge(a,b)
        graph.remove_node(source)
        graph.add_edge(a,b)
    assert nx.is_isomorphic(graph,nx.Graph(SKEL[row['core']]))
    return graph,safe


def reductions(row):
    g,safe = suppress(row)
    for size in range(len(safe)+1):
        for centers in combinations(safe,size):
            if any(g.has_edge(a,b) for a,b in combinations(centers,2)):
                continue
            h = g.copy()
            for v in centers:
                assert h.degree(v)==3
                h.add_edges_from(combinations(h[v],2))
                h.remove_node(v)
            yield centers,tuple(sorted(tuple(sorted(e)) for e in h.edges))


def dual_edges(edges):
    planar,g = nx.check_planarity(nx.Graph(edges))
    if not planar:
        return None
    faces = {}
    count = 0
    for a,b in g.edges:
        if (a,b) not in faces:
            walk = g.traverse_face(a,b)
            for i,x in enumerate(walk):
                faces[x,walk[(i+1)%len(walk)]] = count
            count += 1
    return tuple((faces[a,b],faces[b,a]) for a,b in edges)


@cache
def align(edges,target,dual):
    if len(edges)!=len(target):
        return None
    source = dual_edges(edges) if dual else edges
    if source is None:
        return None
    matches = nx.isomorphism.GraphMatcher(nx.Graph(source),nx.Graph(target))
    slots = {tuple(sorted(e)):i for i,e in enumerate(target)}
    return min((tuple(slots[tuple(sorted((iso[a],iso[b])))] for a,b in source)
                for iso in matches.isomorphisms_iter()), default=None)


@cache
def trees(edges):
    vertices = set(v for e in edges for v in e)
    result = set()
    for indices in combinations(range(len(edges)),len(vertices)-1):
        comps = {v:v for v in vertices}
        for i in indices:
            a,b = (comps[v] for v in edges[i])
            if a==b:
                break
            comps = {v:(a if t==b else t) for v,t in comps.items()}
        else:
            result.add(frozenset(indices))
    return frozenset(result)


@cache
def certify(edges,target,dual,slots):
    source = trees(edges)
    universe = frozenset(range(len(edges)))
    assert sorted(slots)==list(range(len(edges)))
    mapped = {frozenset(slots[i] for i in (universe-t if dual else t)) for t in source}
    assert mapped and mapped == trees(target)
    return len(mapped)


def position(core,slots,alpha,q):
    """The integral I_q on the terminal equals factor times the target position integral."""
    from fractions import Fraction
    name,dual,edges = TARGETS[core]
    assert len(alpha)==len(edges) and sorted(slots)==list(range(len(edges)))
    beta = [0]*len(alpha)
    for j,h in zip(slots,alpha,strict=True):
        assert 0<h<q
        beta[j] = h if dual else q-h
    assert sum(beta)==(len(set(v for e in edges for v in e))-1)*q
    return name,edges,tuple(beta),Fraction(prod(factorial(b-1) for b in beta),factorial(q-1))


def build():
    bare,current = gaps()
    path = nx.Graph(TARGETS['V8_1'][2])
    path.remove_nodes_from([2,3])
    assert set(path.edges)=={(0,1),(1,4),(4,5)}
    indices = {}
    catalog = {}
    counts = Counter()
    for i in sorted(current):
        row = ROWS[i]
        assert i==row['index']
        core = row['core']
        available = []
        for centers,edges in reductions(row):
            counts['tested_center_sets'] += 1
            if core not in TARGETS:
                continue
            name,dual,target = TARGETS[core]
            slots = align(edges,target,dual)
            if slots is None:
                continue
            n = certify(edges,target,dual,slots)
            available.append((centers,edges,slots,n))
        if available:
            centers,edges,slots,n = min(available)
            indices[i] = dict(core=core, bare_gap=i in bare, centers=centers, edges=edges,
                              target_slot=slots, trees=n, eligible_sets=len(available))
            counts['eligible_center_sets'] += len(available)
    for core,(name,dual,target) in TARGETS.items():
        selected = [i for i in indices if indices[i]['core']==core]
        catalog[core] = dict(name=name, complement=dual, target_edges=target,
                             bare_gaps=sum(i in bare for i in selected),
                             current_gaps=len(selected))
    supported = set(indices)
    assert (len(bare&supported),len(current&supported))==(172,180)
    assert {tuple(r['centers']) for r in indices.values() if r['core']=='V8_1'}=={()}
    return dict(catalog=catalog, routes=indices, checks=dict(counts),
                bare_included=sorted(bare&supported), first_current_included=sorted(supported),
                bare_outside=sorted(bare-supported), first_current_outside=sorted(current-supported))


if __name__ == '__main__':
    print(json.dumps(build(),indent=2))
