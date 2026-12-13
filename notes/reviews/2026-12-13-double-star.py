"""Independent signs, chart checks and real Euler replay for V8_2 double stars."""
import argparse
import importlib
import json
from pathlib import Path

import networkx as nx
from flint import fmpq as Q
from verify_20261213_bulk3_angular import check, digest, original, DATA

previous = importlib.import_module('2026-12-13-wagner-bare')
CANDIDATES = (253,261,266,273,275,276,277,278)


def symmetry(i,coefficients):
    edges = DATA[i]['edges']
    graph = nx.Graph(edges)
    check(DATA[i]['core']=='V8_2' and sorted(v for v in graph if graph.degree(v)==2)==list(range(8,12)),i)
    it = nx.algorithms.isomorphism.GraphMatcher(graph,graph)
    maps = [p for p in it.isomorphisms_iter() if any(p[j]!=j for j in graph)]
    if i==278:
        p, = maps
        perm = [edges.index([p[u],p[v]]) for u,v in edges]
        check(perm==[3,4,5,0,1,2,6,8,7,11,12,9,10,13,14,15],i)
        check([p[x] for x in range(8,12)]==[8,10,9,11],i)
        check(edges[1]==[0,8] and edges[4]==[1,8],i)
        solve = original(i)
        values = []
        for times in ([Q(2+3*j,4+j) for j in range(16)],
                      [Q(1+j*j,2+5*j) for j in range(16)]):
            v,x = solve(times)
            u,y = solve([times[j] for j in perm])
            check(v and u==v and all(y[r,j]==x[perm[r],k]
                                     for r in range(16) for j,k in enumerate((0,2,1))),i)
            check(all(x[1,j]+x[4,j]==-int(j==0) for j in range(3)),i)
            values.append(str(v))
        return dict(symmetries=2,permutation=perm,densities=values,fixed_source=8,
                    swap_sources=[9,10],
                    slots_1_and_4_first_coordinate={k:str(-Q(a)/2) for k,a in coefficients.items()})
    if i not in (253,261):
        check(not maps,i)
        return dict(symmetries=len(maps)+1)
    p, = maps
    perm = [edges.index([p[u],p[v]]) for u,v in edges]
    check(perm==[1,0,2,5,6,3,4,7,8,9,12,13,10,11,14,15],perm)
    site = 9 if i==253 else 10
    check(edges[4]==[1,site] and edges[6]==[2,site] and all(p[k]==k for k in range(8,12)),i)
    solve = original(i)
    values = []
    for times in ([Q(2+3*j,4+j) for j in range(16)],
                  [Q(1+j*j,2+5*j) for j in range(16)]):
        v,x = solve(times)
        u,y = solve([times[j] for j in perm])
        check(v and u==v and all(y[r,j]==x[perm[r],j] for r in range(16) for j in range(3)),i)
        check(all(x[4,j]+x[6,j]==-int(j==site-8) for j in range(3)),i)
        values.append(str(v))
    return dict(symmetries=2,permutation=perm,densities=values,fixed_source=site,
                slots_4_and_6=[{k:str(-Q(a)/2) for k,a in coefficients.items()}
                               if j==site-8 else {} for j in range(3)])


def inverse():
    """Generate each admissible inverse row for four h=1 examples from graph 266."""
    from itertools import permutations
    p = importlib.import_module('2026-12-13-wagner-cascade')
    data = []
    for a,b,d in [((1,7,3,4),(2,1,6,6),(0,3,3,1,0,2)),
                  ((1,7,4,3),(2,1,5,7),(0,3,3,1,0,2)),
                  ((2,4,6,3),(3,1,4,7),(1,1,2,2,1,2)),
                  ((2,4,6,3),(3,1,4,7),(1,2,1,1,2,2))]:
        n = tuple(x+y for x,y in zip(a,b))
        def charges(t):
            return tuple(16-n[i]-sum(z for ij,z in zip(p.PAIRS,t) if i in ij)
                         for i in range(4))
        def valid(t):
            c = charges(t)
            return max(c+t)<8 and previous.full_condition(a,b,c,t,1)>0
        check(charges(d)==(7,7,1,1) and valid(d),d)
        expected = []
        starts = {d}|{tuple(x+int(i==r)-int(i==s) for i,x in enumerate(d))
                      for r,s in permutations(range(6),2)}
        for t in sorted(starts):
            if not valid(t):
                continue
            for j,l in p.PAIRS:
                order = (j,*sorted({0,1,2,3}-{j,l}),l)
                pairs = [p.PAIRS.index(tuple(sorted((order[x],order[y]))))
                         for x,y in p.PAIRS]
                c0 = tuple(charges(t)[x] for x in order)
                t0 = tuple(t[x] for x in pairs)
                row = p.shifts(c0,t0)
                rhs = {tuple(u[pairs.index(x)] for x in range(6)):w
                       for (v,u),w in row.items()}
                if d not in rhs or not all(valid(x) for x in rhs):
                    continue
                samples = [p.ratio(c0,t0,row,T) for T in ((1,2,3),(-2,3,1))]
                data.append((a,b,d,t,j,l,samples,sorted(rhs.items())))
                expected.append(sorted(rhs.items()))
        actual = [sorted(eq.items()) for x,y,eq in p.cascade.inverse_spectator(n,d)
                  if (x,y)==(a,b)]
        check(expected and sorted(actual)==sorted(expected),(a,b,len(actual),len(expected)))
    return dict(inputs=4,identities=len(data),digest=digest(data))


def verify(i,directory,calibration):
    proof = json.loads((directory/f'{i}.wagner.json').read_text())
    header,scalar = json.loads((directory/f'{i}.scalar.json').read_text())
    check(len(header['route']['centers'])==2,i)
    row = previous.audit(i,directory,calibration)
    row['symmetry'] = symmetry(i,row['channels'])
    row['placement'] = proof['placement']
    row['anchors'] = proof['anchors']
    row['centers'] = header['route']['centers']
    row['contacts'] = proof['endpoint']['contacts']
    row['terminal_sha256'] = proof['terminal_sha256']
    check(proof['terminal_terms']==row['terminals']['terms'],i)
    check(digest(scalar)==row['original']['digest'],i)
    return row


def report(rows):
    rows = sorted(rows,key=lambda r:r['index'])
    check(len({r['index'] for r in rows})==len(rows),'duplicate')
    output = dict(triangles=previous.check_triangles(),rows=rows,bounds=previous.path.distances(rows))
    if any(r['index']==266 for r in rows):
        output['inverse_spectator'] = inverse()
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('indices',nargs='+',type=int,choices=CANDIDATES)
    args = parser.parse_args()
    bank,_ = importlib.import_module('2026-12-13-wagner-cascade').calibration()
    rows = [verify(i,args.archive,bank) for i in args.indices]
    print(json.dumps(report(rows),indent=1,sort_keys=True))


if __name__=='__main__':
    main()
