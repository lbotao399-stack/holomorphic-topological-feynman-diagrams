"""Assemble all eight original two-diamond graphs and remove their seven sparse requests."""
from collections import Counter
from itertools import combinations
import networkx as nx
from scalar import (HERE, ORDER, RANKS, Q, ArgumentParser, Path, json,
                    original, reduce, sha256)
import sys
sys.path.insert(0,str(ORDER/'six-core'))
import classify

INDICES = set(range(418,426))
TARGETS = set(range(418,422))

def terminal_family():
    shape = classify.terminal(classify.original_graph(418))
    assert len(shape)==8 and shape.number_of_edges()==12
    found = {i for i in range(len(reduce.graphs))
             if nx.is_isomorphic(shape,classify.terminal(classify.original_graph(i)))}
    assert found==INDICES


def next_cuts(indices):
    """Classify candidates only. No integral or numerator inference."""
    count = Counter()
    for i in indices:
        chains = reduce.graphs[i]['chains']
        if any(len(c)>3 for c in chains):
            continue
        graph = nx.Graph([(c[0],c[-1]) for c in chains])
        assert len(graph)==10 and graph.number_of_edges()==15
        if nx.edge_connectivity(graph)!=2:
            continue
        types = []
        for e,f in combinations(graph.edges,2):
            broken = graph.copy()
            broken.remove_edges_from([e,f])
            if nx.is_connected(broken):
                continue
            marks = [c for c in chains if len(c)==3]
            parts = sorted(nx.connected_components(broken),key=len)
            if any(sum(c[0] in part and c[-1] in part for c in marks)!=2 for part in parts):
                continue
            assert [len(p) for p in parts]==[4,6]
            for part in parts:
                piece = broken.subgraph(part).copy()
                a,b = [v for v in part if piece.degree[v]==2]
                if piece.has_edge(a,b):
                    assert len(part)==6
                    types.append('parallel_closure')
                else:
                    piece.add_edge(a,b)
                    if len(part)==4:
                        assert nx.is_isomorphic(piece,nx.complete_graph(4))
                    elif nx.is_isomorphic(piece,nx.complete_bipartite_graph(3,3)):
                        types.append('bipartite')
                    else:
                        assert nx.is_isomorphic(piece,nx.circular_ladder_graph(3))
                        types.append('prism')
        if types:
            assert len(set(types))==1
            count[types[0]] += 1
    assert count==dict(prism=51,bipartite=18,parallel_closure=7)
    return dict(count)

def read(path):
    return json.loads(path.read_text())

def subtotal(data):
    weights = original.color_weights
    totals = Counter()
    actions = 0
    for key,values in data.items():
        i = int(key)
        assert len(values)==24
        for p,coeffs in weights(i).items():
            row = tuple(map(Q,values[''.join(map(str,p))]))
            assert len(row)==3
            for perm,sign in reduce.actions(i):
                new = ''.join(str(p[perm.index(j)]) for j in range(4))
                assert row==tuple(sign*Q(x) for x in values[new])
                actions += 1
            for k,v in coeffs.items():
                for j,c in enumerate(row):
                    totals[k,j] += c*v
    return totals,actions

def calculate(stream,emit=None):
    terminal_family()
    groups = [read(HERE/'scalar.json'),read(HERE/'right.json')]
    values = groups[0]['original_geometric'] | groups[1]['original_geometric']
    assert set(map(int,values))==INDICES
    for entry in groups[1]['details'].values():
        c4,c3,c3d,tail = entry['polynomial']
        assert all(Q(y)==2*Q(x) and not Q(z) for x,y,z in zip(c4,c3d,tail))
    for i in range(418,422):
        for p,row in values[str(i)].items():
            assert all(Q(b)==Q(-2,3)*Q(a) for a,b in zip(row,values[str(i+4)][p]))
    direct,actions = subtotal(values)
    for k in RANKS:
        for j in range(3):
            assert sum(Q(g['before_64'][str(k)][j]) for g in groups)==direct[k,j]
            assert sum(Q(g['after_64'][str(k)][j]) for g in groups)==Q(direct[k,j])/64
    prior = read(ORDER/'six-core/assembly.json')
    assert prior['outside_six_vertex_formulas']==dict(graphs=4135,representatives=41238)
    finite = {k:[str(Q(v)+Q(direct[k,j])/64) for j,v in
                 enumerate(prior['finite_channels'][str(k)]+['0'])] for k in RANKS}
    sparse = read(ORDER/'color-spans/flags.json')
    digest = sha256()
    assert sha256(stream.read_bytes()).hexdigest()==sparse['output_sha256']
    retained,targets,excluded = set(),set(),Counter()
    sums = Counter()
    remaining = Counter()
    with stream.open('rb') as rows:
        for line in rows:
            i,p,weights = json.loads(line)
            if i in TARGETS:
                targets.add(i)
                excluded['representatives'] += 1
                excluded['coefficients'] += len(weights)
                for k,v in weights:
                    for j,c in enumerate(values[str(i)][''.join(map(str,p))]):
                        sums[k,j] += Q(c)*Q(v)
                continue
            assert i not in INDICES
            retained.add(i)
            remaining['representatives'] += 1
            remaining['coefficients'] += len(weights)
            digest.update(line)
            if emit:
                emit.write(line)
    assert targets==TARGETS and all(direct[k,j]==sums[k,j] for k in RANKS for j in range(3))
    assert excluded==dict(representatives=7,coefficients=16)
    remaining['graphs'] = len(retained)
    assert remaining==dict(graphs=4131,representatives=37755,coefficients=96557)
    mixed = prior['mixed_powers']
    assert len(mixed)==3 and prior['surviving']['double']==8
    return dict(original_graphs=sorted(INDICES),assignments=sum(map(len,values.values())),
                signed_automorphism_checks=actions,removed_sparse=dict(excluded),
                diamond_before_64={k:[str(direct[k,j]) for j in range(3)] for k in RANKS},
                diamond_after_64={k:[str(Q(direct[k,j])/64) for j in range(3)] for k in RANKS},
                finite_channels=finite,remaining_outside_mixed=dict(remaining),
                pending_including_mixed=dict(graphs=len(retained)+len(mixed),
                                             representatives=remaining['representatives']+8),
                sparse_sha256=sparse['output_sha256'],remaining_sha256=digest.hexdigest(),
                future_side_types=next_cuts(retained),full_i6_computed=False)

if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    parser.add_argument('--emit',type=Path)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    if args.emit:
        with args.emit.open('wb') as out:
            result = calculate(args.stream,out)
    else:
        result = calculate(args.stream)
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'assembly.json'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(text,end='')
