"""Six-loop cubic contacts whose simple series-parallel terminal has six vertices."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
import json
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/'bubbles'),str(HERE.parent/'k4')]
import reduce
from original import GRAPHS,colors,require

FAMILIES = {
    'bipartite_nested':range(11,23),
    'prism_nested_matching':range(23,31),
    'prism_nested_triangle':range(31,55),
    'bipartite_two':range(59,62),
    'prism_two_distinct':range(286,289),
    'prism_two_aligned':range(383,386)
}
IDS = {i for group in FAMILIES.values() for i in group}
TYPES = (13,22)


def original_graph(idx):
    return nx.Graph((a,b) for p in GRAPHS[idx]['chains'] for a,b in zip(p,p[1:]))


def terminal(g):
    graph = g.copy()
    while True:
        v = next((v for v,d in graph.degree() if d==2),None)
        if v is None:
            return graph
        a,b = graph.neighbors(v)
        graph.remove_node(v)
        graph.add_edge(a,b)


def canonical_decorations(core):
    """Ordinary edges store the number of subdivisions, arms store 13 or 22."""
    edges = sorted(tuple(sorted(e)) for e in core.edges)
    group = list(nx.isomorphism.GraphMatcher(core,core).isomorphisms_iter())
    permutations = [tuple(edges.index(tuple(sorted((p[a],p[b])))) for a,b in edges) for p in group]
    triangles = [set(s) for s in combinations(core,3) if len(core.subgraph(s).edges)==3]
    candidates = []
    for arm in range(9):
        for i,j in combinations_with_replacement([x for x in range(9) if x!=arm],2):
            for kind in TYPES:
                row = [0]*9
                row[arm] = kind
                row[i] += 1
                row[j] += 1
                candidates.append(tuple(row))
    for i,j in combinations(range(9),2):
        for a,b in product(TYPES,repeat=2):
            row = [0]*9
            row[i],row[j] = a,b
            candidates.append(tuple(row))
    require(len(candidates)==792,'Decorations before cuts')
    classes = {}
    valid = 0
    for row in candidates:
        active = [set(e) for e,kind in zip(edges,row) if kind]
        if set.intersection(*active):
            continue
        if any(not any(e<=triangle for e in active) for triangle in triangles):
            continue
        valid += 1
        orbit = [tuple(row[j] for j in p) for p in permutations]
        rep = min(orbit)
        stabilizer = orbit.count(rep)
        classes[rep] = stabilizer*2**row.count(22)
    require(sum(len(group)*2**row.count(22)//aut for row,aut in classes.items())==valid,
            'Orbit sizes')
    return edges,valid,classes


def build(edges,row):
    graph = nx.Graph()
    label = iter(range(6,14))
    single = sum(n in TYPES for n in row)==1
    for (a,b),kind in zip(edges,row):
        if kind not in TYPES:
            nx.add_path(graph,[a,*[next(label) for j in range(kind)],b])
            continue
        if single:
            u,v = next(label),next(label)
            nx.add_path(graph,[a,u,v,b])
            a,b = u,v
        left,right,p,q = (next(label) for j in range(4))
        graph.add_edges_from(((a,left),(right,b)))
        if kind==13:
            nx.add_path(graph,[left,p,q,right])
            graph.add_edge(left,right)
        else:
            nx.add_cycle(graph,[left,p,right,q])
    require(len(graph)==14 and len(graph.edges)==19,'Original contact')
    return graph


def lifted_groups():
    """Reassemble the detector rows on exactly this closed subset of the exchange map."""
    reduced = defaultdict(Counter)
    before = {}
    archive = json.loads((HERE.parent/'bubbles/reduction.json').read_text())
    require(all((i in IDS)==(j in IDS) for i,j,_ in archive['replacements']),'Exchange subset')
    for i in sorted(IDS):
        g = GRAPHS[i]
        rows = reduce.old.representatives(g,colors()[i]['bare'])[2]
        before[i] = len(rows)
        index,moves = reduce.moves(i)
        for p,n,terms in rows:
            for q,factor in reduce.expand(p,moves):
                key,sign = reduce.canonical(index,q)
                if sign:
                    for rank,value in terms:
                        reduced[index,key][rank] += sign*factor*n*value/g['aut']
    after = Counter(i for (i,p),terms in reduced.items() if any(terms.values()))
    return before,after


def arm_data(i,g):
    if i<55:
        blocks = [[(2,8,1,7),(8,0,9,1)]]
    else:
        far = (6,4,5,3) if i<=61 else (7,4,5,6) if i<=288 else (7,4,5,2)
        blocks = [[(8,0,9,1)],[far]]
    arms = []
    for block in blocks:
        a,b,c,d = block[-1]
        chains = [p for p in GRAPHS[i]['chains'] if (p[0],p[-1])==(b,c)]
        shape = tuple(len(p)-1 for p in chains)
        require(shape in ((1,3),(2,2)),'Terminal pair')
        for a,b,c,d in block:
            require(g.has_edge(a,b) and g.has_edge(c,d),'Directed leads')
        if len(block)==2:
            require(g.has_edge(8,1),'Intermediate direct path')
        arms.append(dict(layers=block,shape=shape))
    return arms


def calculate():
    found = {i:original_graph(i) for i in range(len(GRAPHS))
             if len(terminal(original_graph(i)))==6}
    require(set(found)==IDS,'Original census scan')
    summary = {}
    matched = {}
    for name,core in [('bipartite',nx.complete_bipartite_graph(3,3)),('prism',nx.circular_ladder_graph(3))]:
        edges,valid,classes = canonical_decorations(core)
        summary[name] = dict(before_cuts=792,after_cuts=valid,orbits=len(classes))
        for row,aut in classes.items():
            g = build(edges,row)
            i, = (j for j,h in found.items() if nx.is_isomorphic(g,h))
            require(i not in matched and GRAPHS[i]['aut']==aut,'Unique isomorphism class and group')
            require(sum(1 for _ in nx.isomorphism.GraphMatcher(g,g).isomorphisms_iter())==aut,
                    'Original symmetry order')
            matched[i] = name
    require(set(matched)==IDS,'All matches')
    before,after = lifted_groups()
    results = []
    for family,indices in FAMILIES.items():
        rows = []
        for i in indices:
            g = found[i]
            arms = arm_data(i,g)
            core = terminal(g)
            require(family.startswith(matched[i]),'Terminal class')
            ordinary = [p for p in GRAPHS[i]['chains'] if p[0] in core and p[-1] in core]
            marked = [(a['layers'][0][0],a['layers'][0][3]) for a in arms]
            require({frozenset(e) for e in core.edges}==
                    {frozenset((p[0],p[-1])) for p in ordinary}|set(map(frozenset,marked)),'Terminal labels')
            require(len(ordinary)+len(arms)==9,'Terminal edges')
            if family.startswith('prism'):
                triangle = [bool(set(core[a])&set(core[b])) for a,b in marked]
                require(all(triangle) if 'matching' not in family else not any(triangle),'Triangular marks')
                if len(marked)==2:
                    count = sum(core.has_edge(a,b) for a in marked[0] for b in marked[1])
                    require(count==(2 if 'aligned' in family else 1),'Prism matching')
            target,_ = reduce.moves(i)
            rows.append(dict(index=i,aut=GRAPHS[i]['aut'],arms=arms,
                             ordinary_marks=[p for p in ordinary if len(p)>2],
                             original_representatives=before[i],exchange_target=target,
                             surviving_representatives=after[i]))
        results.append(dict(family=family,terminal_edges=sorted(tuple(sorted(e)) for e in core.edges),
                            graphs=len(rows),before=sum(before[i] for i in indices),
                            after=sum(after[i] for i in indices),records=rows))
    return dict(scanned=len(GRAPHS),enumeration=summary,graphs=len(matched),
                before=sum(before.values()),after=sum(after.values()),after_graphs=len(after),families=results)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    options = parser.parse_args()
    output = calculate()
    text = json.dumps(output,indent=2)+'\n'
    path = HERE/'classification.json'
    if options.write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Classification archive')
    for group in output['families']:
        del group['records'], group['terminal_edges']
    print(json.dumps(output,indent=2))
