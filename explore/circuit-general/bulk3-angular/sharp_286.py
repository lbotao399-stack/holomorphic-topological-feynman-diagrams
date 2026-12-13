"""Ranks and original-edge witnesses for the two fully integrated cube graphs."""
from fractions import Fraction
import json
from pathlib import Path

from direct_rank import COLUMNS, determinant, row

HERE = Path(__file__).resolve().parent


def load(i):
    data = json.loads((HERE/f'direct_{i}.json').read_text())
    assert data['index']==i
    bare = row(data['bare_coefficient'])
    currents = [[row(c) for c in edge] for edge in data['first_current_coefficients']]
    assert len(currents)==16 and all(len(e)==3 for e in currents)
    return bare,currents


def rank(rows):
    mat = {}
    selected = []
    for i,r in enumerate(rows):
        v = list(r)
        for k in sorted(mat):
            if v[k]:
                v = [x-v[k]*y for x,y in zip(v,mat[k],strict=True)]
        if any(v):
            k = next(j for j,x in enumerate(v) if x)
            mat[k] = [x/v[k] for x in v]
            selected.append(i)
    return selected


def trial(indices,vec,records):
    edges,rows = [],[]
    for i in indices:
        for e,cs in enumerate(records[i][1]):
            edges.append((i,e))
            rows.append([sum(q*c for q,c in zip(vec,col,strict=True)) for col in zip(*cs)])
    selected = rank(rows)
    result = dict(direction=vec,rank=len(selected),rows=[edges[i] for i in selected])
    if len(selected)==5:
        result['determinant'] = str(determinant([rows[i] for i in selected]))
    return result


def main():
    records = {i:load(i) for i in (286,307)}
    graph = json.loads((HERE/'direct_286.json').read_text())['original']
    roots = list(range(12))
    for j,(a,b) in enumerate(graph['edges']):
        if j in (5,7,11,14,15):
            continue
        x,y = roots[a],roots[b]
        assert x!=y
        roots = [x if r==y else r for r in roots]
    assert len(set(roots))==1
    bare,currents = records[286]
    A,B,C,D,E = [currents[j//3][j%3] for j in (17,34,35,46,47)]
    for k,(q,a,b,c,d,e) in enumerate(zip(bare,A,B,C,D,E,strict=True)):
        assert e==3*q/8
        chords = [[q/2-b+c,q/2+a-b+c,a], [b-c,b-2*c,-c], [b-c,b,c],
                  [e-d,-d,e-2*d], [e-d,d,e]]
        for j,values in zip((5,7,11,14,15),chords,strict=True):
            assert values==[x[k] for x in currents[j]]
    L,aligned = records[307]
    F = aligned[15][1]
    H = [x-y for x,y in zip(B,C,strict=True)]
    for k,(l,f) in enumerate(zip(L,F,strict=True)):
        assert [x[k] for x in aligned[14]]==[3*l/8-f,-f,3*l/8-2*f]
        assert [x[k] for x in aligned[15]]==[3*l/8-f,f,3*l/8]
    for edge in aligned:
        assert len(rank([L,F]+edge))==2
        assert len(rank([L,[x+y-z for x,y,z in zip(*edge)]]))==1
    V = {'K':bare,'A':A,'B':B,'C':C,'D':D,'H':H,'L':L,'F':F}
    for name,i in (('P',236),('Q',288)):
        V[name] = row(json.loads((HERE/f'bare_{i}.json').read_text())['bare_coefficient'])
    checks = []
    for space,v in (('KABCDLF',(1,2,3)),('KACDLF',(1,-1,3)),('KHDLF',(2,1,-1)),
                    ('KHL',(1,1,-1)),('KDLF',(1,-1,1))):
        combined = [V[c] for c in space]
        count = len(rank(combined))
        assert count==trial([286,307],v,records)['rank']
        for i in records:
            for edge in records[i][1]:
                value = [sum(t*x for t,x in zip(v,d)) for d in zip(*edge)]
                assert len(rank(combined+[value]))==count
        checks.append(dict(generators=space,rank=count,
                           with_P=len(rank(combined+[V['P']])),
                           with_Q=len(rank(combined+[V['Q']])),
                           with_PQ=len(rank(combined+[V['P'],V['Q']]))))
    determinants = {s:str(determinant([V[c] for c in s])) for s in ('PKQLF','PKQLH','KACLF','KABCL')}
    assert all(Fraction(x) for x in determinants.values())
    assert all(r['with_PQ']==5 for r in checks)
    directions = [(1,0,0),(0,1,0),(0,0,1),(1,2,3),(1,3,2),(2,1,3)]
    print(json.dumps(dict(columns=COLUMNS,free_rows=[list(map(str,v)) for v in (bare,A,B,C,D)],
                          free_rank=len(rank([bare,A,B,C,D])),
                          determinants=determinants,spaces=checks,
                          cube=[trial([286],v,records) for v in directions],
                          both=[trial([286,307],v,records) for v in directions]),indent=2))


if __name__=='__main__':
    main()
