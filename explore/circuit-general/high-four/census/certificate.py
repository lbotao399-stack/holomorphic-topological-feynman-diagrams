"""Recompute every graph, insertion orbit, source witness and root orientation."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
import gzip
import json
import sys

from flint import fmpz_mat
import networkx as nx

from enumerate_four import census,record,require,rooted,skeletons
from witness import Graph,PRIME,determinant,frame,nmod_mat,point,sources,supports

HERE = Path(__file__).resolve().parent
TYPES = ('tree','cycle','theta','dumbbell','K4','doubled-opposites','cubic-4-loops-1',
         'cubic-4-loops-2','cubic-4-loops-3')


def compact(g):
    members = {v:part[0] for part in g['orbits'] for v in part}
    orbit = ''.join(chr(65+members[i]) for i in range(len(members)))
    classes = ''.join(str(TYPES.index(r['internal'])) for r in g['roots'])
    return [g['sk'],''.join(map(str,g['lengths'])),g['aut'],orbit,classes]


def load(D):
    """Read the compact table, reconstruct the canonical graphs and check all recorded orbits."""
    data = json.loads(gzip.decompress((HERE/'catalogue.json.gz').read_bytes()))
    for i,entry in enumerate(data[str(D)]):
        sk,lengths = entry[:2]
        skeleton = skeletons()[sk]
        it = iter(map(int,lengths))
        row = tuple(tuple(next(it) for j in range(m)) for m in skeleton[2])
        g = record(D,i,sk,skeleton,row)
        require(compact(g)==entry,'Corrupt entry')
        yield g


@cache
def detection_bound(sk):
    degrees,pairs,multiplicity,_,_ = skeletons()[sk]
    graph = Graph(len(degrees),[e for e,m in zip(pairs,multiplicity) for _ in range(m)])
    columns = tuple(zip(*graph.fundamental_cycles()))
    squares = [[col[i]*col[j] for i,j in combinations_with_replacement(range(4),2)] for col in columns]
    require(all(any(row) for row in squares),'Bridge')
    return fmpz_mat(squares).rank()-1


def oriented(D,g,chart):
    graph = Graph(4*D-2,g['edges'])
    B = graph.incidence()
    sign = 1 if fmpz_mat([*zip(*B),*chart[1]]).det()>0 else -1
    return sign**D*pow(chart[0][-1],-1,PRIME)%PRIME


def transported(D,g,root,chart,original):
    moved = rooted(D,g,root['vertex'])
    edges = moved['edges']
    labels = moved['vertex_labels']
    graph = Graph(4*D-2,edges)
    C = graph.fundamental_cycles()
    times = tuple(chart[0][v] for v in moved['old_edges'])
    eq = list(zip(*graph.incidence()))+[tuple(x*y for x,y in zip(row,times)) for row in C]
    mat = nmod_mat(eq,PRIME)
    moved_sources = [None]*graph.nv
    for v,p in enumerate(sources(D,root['support'])):
        moved_sources[labels[v]] = p
    rhs = nmod_mat(moved_sources[:-1]+[(0,)*D]*4,PRIME)
    Y = mat.solve(rhs).tolist()
    cols = [[int(v) for v in row] for row in zip(*Y)]
    jac = nmod_mat([[x*y for x,y in zip(c[:-1],row)] for row in cols for c in C],PRIME)
    signed = (int(jac.det())*oriented(D,moved,(times,C)))%PRIME
    require(signed==moved['orientation']*original%PRIME,'Root orientation')
    require(tuple(i for i,p in enumerate(moved_sources) if any(p))==moved['support'],'Source transport')
    return signed


def digest(hasher,data):
    hasher.update((json.dumps(data,separators=(',',':'))+'\n').encode())


def encode_counts(counts):
    return {str(k):str(v) if isinstance(v,Q) else v for k,v in sorted(counts.items())}


def benchmark(rows):
    """Locate the 63 earlier eight-dimensional tree insertions by rooted isomorphism."""
    archive = HERE.parents[2]/'taxonomy/8d-order-four/kernels.json'
    earlier = json.loads(archive.read_text())
    require(len(rows)==len(earlier)==63,'Tree count')
    # The sole vertex of degree five is intrinsic.
    candidates = {i:nx.Graph(g['edges']) for i,g in rows}
    ids = []
    for item in earlier:
        graph = nx.Graph(item['edges'])
        require(graph.degree(item['nv']-1)==5,'Tree root')
        i, = [i for i,other in candidates.items() if nx.vf2pp_is_isomorphic(other,graph)]
        ids.append(i)
    require(len(set(ids))==63,'Tree archive coverage')
    return ids


def check(D):
    tables = defaultdict(Counter)
    graphs,systems,roots,marked = [],sha256(),sha256(),sha256()
    trees = []
    for g in census(D):
        graphs.append(compact(g))
        index = g['index']
        bound = detection_bound(g['sk'])
        tables['core'][g['core']] += 1
        tables['degree_bound'][bound] += 1
        tables['unrooted_mass']['all'] += Q(1,g['aut'])
        tables['labelled']['unrooted'] += factorial(4*D-2)//g['aut']
        tables['skeleton'][g['sk']] += 1
        tables['bivalent_vertices'][len(g['bivalent'])] += 1
        if g['cubic']:
            tables['cubic'][g['core']] += 1
            tables['unrooted_mass']['cubic'] += Q(1,g['aut'])
        chart = point(D,g)
        require(chart is not None,'Voltage determinant')
        cofactor = oriented(D,g,chart)
        values = {}
        for support in supports(g):
            value,zero = determinant(D,support,chart)
            require(value!=0 and not zero,('Witness',D,index,support))
            signed = cofactor*value%PRIME
            values[support] = signed
            tables['tested_support_size'][len(support)] += 1
            digest(systems,[index,support,signed])
        for root in g['roots']:
            deg = root['degree']
            count = len(root['orbit'])
            require(root['stabilizer']*count==g['aut'],'Orbit mass')
            tables['root_degree'][deg] += 1
            tables['root_mass'][deg] += Q(1,root['stabilizer'])
            tables['labelled']['rooted'] += factorial(4*D-2)//root['stabilizer']
            tables['root_core_'+str(deg)][g['core']] += 1
            tables['internal'][root['internal']] += 1
            tables['root_support_size'][len(root['support'])] += 1
            value = transported(D,g,root,chart,values[root['support']])
            digest(roots,[index,root['vertex'],root['support'],value])
            if deg==5:
                trees.append((index,g))
        digest(marked,g)
        if (index+1)%2000==0:
            print(D,index+1,file=sys.stderr,flush=True)
    ns = sum(tables['tested_support_size'].values())
    nr = sum(tables['root_degree'].values())
    total_root_mass = str(sum(tables['root_mass'].values()))
    result = dict(unrooted=len(graphs),cubic=sum(tables['cubic'].values()),rooted=nr,root_mass=total_root_mass,
                  graphs_sha256=marked.hexdigest(),support_sha256=systems.hexdigest(),
                  rerooted_sha256=roots.hexdigest(),support_tests=ns,
                  nonzero_current_entries=ns*D*(4*D+1),
                  tables={k:encode_counts(v) for k,v in sorted(tables.items())})
    if D==4:
        result['eight_dimensional_tree_indices'] = benchmark(trees)
    return graphs,result


def build():
    data = dict(schema=['skeleton','lengths','automorphism_order','vertex_orbits','internal_types'],
                types=TYPES,skeletons=[[len(deg),list(zip(pairs,m)),core]
                                       for deg,pairs,m,_,core in skeletons()])
    summary = {'modulus':PRIME}
    for D in (4,5):
        data[str(D)],summary[str(D)] = check(D)
    text = (json.dumps(data,separators=(',',':'))+'\n').encode()
    summary['catalogue_uncompressed_sha256'] = sha256(text).hexdigest()
    return text,json.dumps(summary,indent=2)+'\n'


if __name__=='__main__':
    text,summary = build()
    catalogue,receipt = HERE/'catalogue.json.gz',HERE/'counts.json'
    if sys.argv[1:]==['--write']:
        catalogue.write_bytes(gzip.compress(text,compresslevel=9,mtime=0))
        receipt.write_text(summary)
    else:
        require(gzip.decompress(catalogue.read_bytes())==text,'Compact census')
        require(receipt.read_text()==summary,'Counts and witnesses')
    print('All unrooted graphs, insertion orbits and source witnesses verified.')
