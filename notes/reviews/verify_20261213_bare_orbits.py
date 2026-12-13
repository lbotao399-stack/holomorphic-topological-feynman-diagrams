"""Original six-loop detector with source-pair and graph symmetry reduction."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import json

from flint import fmpz_mat
import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
SIX = ROOT / 'explore/five-d-cs-costello/order-six'
P = ((1,0),(0,1),(1,1),(-2,-2))
PERMS = list(permutations(range(4)))
SWAP = (1,0,2,3)


def check(ok, label):
    if not ok:
        raise ArithmeticError(str(label))


def sign(word):
    return (-1)**sum(i>j for i,j in combinations(word,2))


def key(p):
    return min(p,tuple(SWAP[i] for i in p))


def weight(p, tensor):
    # Fundamental matrix units multiply only if adjacent indices match.
    result = Counter()
    for term in tensor:
        if all((p[i]+1)%4 == p[j] for word in term['trace']
               for i,j in zip(word,word[1:]+word[:1])):
            for rank, c in term['rank_coefficients']:
                result[rank] += sign(p)*c
    return result


def cycle_basis(edges):
    # Chord coordinates normalized to the identity. For each chord
    # complete the directed loop by travelling back through tree edges.
    tree = nx.Graph()
    tree.add_nodes_from(range(14))
    chords = []
    for e,(u,v) in enumerate(edges):
        if nx.has_path(tree,u,v):
            chords.append(e)
        else:
            tree.add_edge(u,v)
    check(len(chords)==6,'loop number')
    rows = []
    for chord in chords:
        u,v = edges[chord]
        path = nx.shortest_path(tree,v,u)
        steps = set(zip(path,path[1:]))
        steps.add((u,v))
        rows.append([int((a,b) in steps)-int((b,a) in steps) for a,b in edges])
    return chords,rows


def symmetries(graph,edges,chords,cycles):
    if graph['aut']==1:
        yield (0,1,2,3),1
        return
    net = nx.Graph()
    net.add_edges_from(edges)
    # Reject every missing or repeated map by comparison to the independent census.
    maps = list(nx.algorithms.isomorphism.GraphMatcher(net,net).isomorphisms_iter())
    check(len(maps)==graph['aut'],'original automorphism order')
    for mapping in maps:
        vm = tuple(mapping[i] for i in range(14))
        em, reversals = [], []
        for a,b in edges:
            u,v = vm[a],vm[b]
            if (u,v) in edges:
                em.append(edges.index((u,v)))
                reversals.append(1)
            else:
                em.append(edges.index((v,u)))
                reversals.append(-1)
        target = [[0]*19 for _ in range(6)]
        for i,row in enumerate(cycles):
            for j,n in enumerate(row):
                target[i][em[j]] = n*reversals[j]
        action = fmpz_mat([[row[k] for k in chords] for row in target])
        check(action*fmpz_mat(cycles)==fmpz_mat(target), 'cycle basis transformation')
        geometric = sign(em)*int(action.det())
        check(geometric == sign(vm)*(-1)**reversals.count(-1), 'orientation')
        yield tuple(v-10 for v in vm[10:]),geometric


def columns(chains,cycles,p):
    vectors, start = [], 0
    for chain in chains:
        x,y = 0,0
        for v in chain[1:-1]:
            a,b = P[p[v-10]]
            x += a
            y += b
            vectors.append([r*c[start] for r in (x,y) for c in cycles])
        start += len(chain)-1
    check(len(vectors)==4,'external chain columns')
    return fmpz_mat(vectors).rank()


def representatives(graph,tensor):
    groups = defaultdict(Counter)
    for p in PERMS:
        groups[key(p)].update(weight(p,tensor))
    groups = {p:{r:v for r,v in w.items() if v} for p,w in groups.items() if any(w.values())}
    edges = [(a,b) for chain in graph['chains'] for a,b in zip(chain,chain[1:])]
    chords,cycles = cycle_basis(edges)
    actions = list(symmetries(graph,edges,chords,cycles))
    kept = {}
    for p,row in groups.items():
        dep = any(len(path)==4 and {p[i-10] for i in path[1:-1]}=={2,3}
                  for path in graph['chains'])
        check((columns(graph['chains'],cycles,p)<4)==dep, 'vertical rank')
        if not dep:
            kept[p] = row

    def image(p, permutation):
        return key(tuple(p[permutation.index(j)] for j in range(4)))

    result = []
    for p,w in kept.items():
        orbit = set()
        for perm,sgn in actions:
            q = image(p,perm)
            check(q in kept and {r:sgn*c for r,c in kept[q].items()} == w, 'signed color')
            orbit.add(q)
        if p == min(orbit):
            check(graph['aut'] % len(orbit) == 0, 'stabilizer')
            result.append([p,len(orbit),sorted(w.items())])
    check(sum(n for _,n,_ in result)==len(kept), 'mode partition')
    return len(groups),len(kept),result


def audit(stream=None):
    gpath = SIX/'census/graphs_10.json'
    cpath = SIX/'census/six_loop_colors.json'
    inputs = [json.loads(path.read_text()) for path in (gpath,cpath)]
    hist = [Counter(),Counter(),Counter()]
    digest = sha256()
    empties, first = [], []
    counts = [0,0,0]
    for i,(graph,color) in enumerate(zip(*inputs,strict=True)):
        check(i==color['graph'],'graph number')
        if not color['bare']:
            continue
        left, right, rows = representatives(graph,color['bare'])
        for j,num in enumerate([left,right,len(rows)]):
            hist[j][num] += 1
            counts[j] += num
        if not rows:
            empties.append(i)
        if i<3:
            first.append([i,right,len(rows)])
        line = json.dumps([i,graph['aut'],rows], separators=(',',':'))+'\n'
        digest.update(line.encode())
        if stream:
            stream.write(line)

    old = json.loads((SIX/'quadratic/bare_detector.json').read_text())
    check(empties == old['zero_on_original_detector'], 'empty graphs')
    for j,label in enumerate(('color_pairs','splitting_columns')):
        check({str(k):n for k,n in hist[j].items()} == old['histogram_after_'+label], label)
    return {'input_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                            for p in (gpath,cpath)}, 'full_color_nonzero':sum(hist[0].values()),
            'zero_on_detector':empties, 'after_color_pairs':counts[0],
            'after_vertical_rank':counts[1], 'after_automorphisms':counts[2],
            'after_automorphisms_histogram':dict(sorted(hist[2].items())),
            'first_three_graphs_before_after':first,
            'excluding_first_three_graphs':counts[2]-sum(row[-1] for row in first),
            'representative_stream_sha256':digest.hexdigest()}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--emit', type=Path, help='Write exact orbit weights as JSON lines')
    args = parser.parse_args()
    if args.emit:
        with args.emit.open('w') as stream:
            result = audit(stream)
    else:
        result = audit()
    print(json.dumps(result, indent=2, sort_keys=True))
