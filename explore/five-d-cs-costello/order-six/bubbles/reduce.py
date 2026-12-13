"""Exchange the two tails of a split parallel pair in the six-loop detector."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import io
import networkx as nx
import json
import sys
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REVIEWS = ROOT/'notes/reviews'
sys.path.insert(0,str(REVIEWS))
import verify_20261213_bare_orbits as old

graphs = json.loads((HERE.parent/'census/graphs_10.json').read_text())
index_of = {tuple(map(tuple,g['chains'])):i for i,g in enumerate(graphs)}
assert len(index_of)==4420


def cycle_basis(chains):
    tree = nx.Graph()
    tree.add_nodes_from(range(10))
    chords = []
    for k,p in enumerate(chains):
        if nx.has_path(tree,p[0],p[-1]):
            chords.append(k)
        else:
            tree.add_edge(p[0],p[-1],idx=k)
    assert len(chords)==6
    result = []
    for k in chords:
        p = chains[k]
        path = nx.shortest_path(tree,p[-1],p[0])
        row = [0]*15
        row[k] = 1
        for a,b in zip(path,path[1:]):
            j = tree[a][b]['idx']
            row[j] = 1 if a==chains[j][0] else -1
        result.append(row)
    return result


def orientation(chains,cycles):
    # Incidence rows followed by a fixed, expanded basis of core cycles.
    edges = [(a,b) for p in chains for a,b in zip(p,p[1:])]
    incidence = [[int(a==v)-int(b==v) for a,b in edges] for v in range(13)]
    expanded = [[c for c,p in zip(row,chains) for _ in p[1:]] for row in cycles]
    assert fmpz_mat(incidence)*fmpz_mat(expanded).transpose()==fmpz_mat(13,6)
    orientation = int(fmpz_mat(incidence+expanded).det())
    assert orientation
    return 1 if orientation>0 else -1


def moves(i):
    chains = list(graphs[i]['chains'])
    pairs = []
    for a,b in combinations(range(15),2):
        x,y = chains[a],chains[b]
        if x[0]!=y[0] or x[-1]!=y[-1]:
            continue
        assert a+1==b and (len(x),len(y)) in ((2,4),(3,3))
        if len(x)!=3:
            continue
        cycles = cycle_basis(chains)
        before = orientation(chains,cycles)
        pairs.append((x[1]-10,y[1]-10))
        chains[a] = [x[0],x[-1]]
        chains[b] = [x[0],x[1],y[1],x[-1]]
        assert orientation(chains,cycles) == -before
    target = index_of[tuple(map(tuple,chains))]
    return target,pairs


@cache
def actions(i):
    graph = graphs[i]
    edges = [(a,b) for p in graph['chains'] for a,b in zip(p,p[1:])]
    return list(old.symmetries(graph,edges,*old.cycle_basis(edges)))


@cache
def canonical(i,p):
    # A representative fixed with negative sign vanishes.
    if any(len(ch)==4 and {p[ch[1]-10],p[ch[2]-10]}=={2,3} for ch in graphs[i]['chains']):
        return None,0
    orbit = defaultdict(set)
    for perm,sign in actions(i):
        q = old.key(tuple(p[perm.index(j)] for j in range(4)))
        orbit[q].add(sign)
    rep = min(orbit)
    return (rep,next(iter(orbit[rep]))) if len(orbit[rep])==1 else (None,0)


def expand(p,pairs):
    result = [(tuple(p),F(1))]
    for a,b in pairs:
        new = []
        for r,c in result:
            s = list(r)
            s[a],s[b] = r[b],r[a]
            new.extend(((r,-c/3),(tuple(s),c/3)))
        result = new
    return result


def from_stream(stream,summary=None):
    movesets = [moves(i) for i in range(len(graphs))]
    data = defaultdict(Counter)
    source = set()
    altered,vanished = 0,0
    for line in stream.splitlines():
        i,aut,rows = json.loads(line)
        if i<3: continue
        target,pairs = movesets[i]
        if pairs:
            altered += len(rows)
        for p,n,terms in rows:
            source.add((i,tuple(p)))
            for s,c in expand(p,pairs):
                rep,sign = canonical(target,s) if target!=i else (s,1)
                if not sign:
                    vanished += 1
                    continue
                for rank,w in terms:
                    data[target,rep][rank] += sign*c*n*w/aut
    data = {k:{r:v for r,v in row.items() if v} for k,row in data.items() if any(row.values())}
    kept = {(i,p) for i,p in source if not movesets[i][1]}
    assert set(data)==kept
    assert len(source)==42139 and len(data)==41434
    assert altered==705 and vanished==0
    if summary is not None:
        summary.update(dict(input_graphs=len({i for i,p in source}),
                            input_representatives=len(source),
                            replaced_graphs=len({i for i,p in source-kept}),
                            replaced_representatives=altered,
                            target_graphs=len({i for i,p in data}),
                            target_representatives=len(data),
                            target_nonzero_coefficients=sum(map(len,data.values())),
                            move_counts=dict(Counter(len(m) for j,m in movesets)),
                            verified_orientation_reversals=sum(len(m) for j,m in movesets),
                            replacements=[[i,j,pairs] for i,(j,pairs) in enumerate(movesets) if pairs]))
    return data


def ladder_test():
    # On the three integrated graphs check both signs at every assignment.
    from itertools import permutations
    solved = json.loads((HERE.parent/'ladders/values.json').read_text())['graphs']
    momenta = ((1,2),(3,-2),(-4,1),(0,-1))
    def bracket(i,j):
        a,b = momenta[i]
        c,d = momenta[j]
        return a*d-b*c
    def value(i,p):
        return F(solved[i]['geometric_multiplier'])*(bracket(*p[:2])*bracket(*p[2:]))**3
    for i in (1,2):
        j,pairs = moves(i)
        assert j==0
        for p in permutations(range(4)):
            assert value(i,p) and value(i,p)==sum(c*value(j,q) for q,c in expand(p,pairs))
    return 48


def calculate(emit=None,prior=None):
    source = REVIEWS/'2026-12-13-bare-orbits.json'
    if prior:
        stream = prior.read_text()
    else:
        out = io.StringIO()
        old.audit(out)
        stream = out.getvalue()
    original = json.loads(source.read_text())['representative_stream_sha256']
    assert sha256(stream.encode()).hexdigest()==original
    summary = dict(original_sha256=original,solved_ladder_checks=ladder_test())
    data = from_stream(stream,summary)
    digest = sha256()
    for (i,p),terms in sorted(data.items()):
        line = json.dumps([i,p,[[k,str(v)] for k,v in sorted(terms.items())]],
                          separators=(',',':'))+'\n'
        digest.update(line.encode())
        if emit:
            emit.write(line)
    summary['remaining_stream_sha256'] = digest.hexdigest()
    paths = (Path(__file__),source,Path(old.__file__),HERE.parent/'census/graphs_10.json',
             HERE.parent/'census/six_loop_colors.json',HERE.parent/'ladders/values.json')
    summary['input_sha256'] = {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths}
    return summary


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--emit',type=Path,help='Write rational requests as compact JSON lines.')
    parser.add_argument('--prior',type=Path,help='Use a saved input stream with the archived hash.')
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    if args.emit:
        with args.emit.open('w') as output:
            result = calculate(output,args.prior)
    else:
        result = calculate(prior=args.prior)
    path = HERE/'reduction.json'
    text = json.dumps(result,sort_keys=True,indent=2)+'\n'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(json.dumps({k:v for k,v in result.items() if k!='replacements'},indent=2,sort_keys=True))
