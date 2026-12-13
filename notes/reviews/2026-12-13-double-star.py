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
    if i not in (253,261):
        check(len(maps)==int(i==278),i)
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
    return dict(triangles=previous.check_triangles(),rows=rows,bounds=previous.path.distances(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('indices',nargs='+',type=int,choices=CANDIDATES)
    args = parser.parse_args()
    bank = previous.first.calibrate()
    rows = [verify(i,args.archive,bank) for i in args.indices]
    print(json.dumps(report(rows),indent=1,sort_keys=True))


if __name__=='__main__':
    main()
