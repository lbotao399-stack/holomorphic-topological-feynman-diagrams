"""Coefficient ranks of the four integrated original graphs and ordered directions."""
from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
COLUMNS = ['1','z3','z5','z3*z3','z7']


def row(d):
    assert set(d)<=set(COLUMNS)
    return [Fraction(d.get(key,0)) for key in COLUMNS]


def determinant(matrix):
    assert len(matrix)==5 and all(len(v)==5 for v in matrix)
    return sum((-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*
               prod(v[j] for v,j in zip(matrix,p,strict=True)) for p in permutations(range(5)))


def main():
    indices = [236,286,288,307]
    values = []
    edges = {}
    for i in indices:
        data = json.loads((HERE/(('direct_' if i==307 else 'bare_')+f'{i}.json')).read_text())
        assert data['index']==i and data['original']['S0']==[8,9,10,11]
        assert data['integrations'][0]['channels']==data['bare_coefficient']
        values.append(row(data['bare_coefficient']))
        edges[i] = []
        for v in (8,9,10):
            cut = [[e,1 if a==v else -1] for e,(a,b) in enumerate(data['original']['edges'])
                   if v in (a,b)]
            assert len(cut)==2
            edges[i].append(cut)
    assert data['original']['edges'][1]==[0,2]
    tensor = [[row(c) for c in slot] for slot in data['first_current_coefficients']]
    assert len(tensor)==16 and all(len(r)==3 for r in tensor)
    for a,cut in enumerate(edges[307]):
        for k in range(5):
            assert sum(s*tensor[e][a][k] for e,s in cut)==values[-1][k]
    certificates = []
    for a in range(3):
        matrix = values+[tensor[1][a]]
        d = determinant(matrix)
        assert d
        certificates.append(dict(direction=a,rows=[list(map(str,x)) for x in matrix],
                                 determinant=str(d)))
    print(json.dumps(dict(columns=COLUMNS,bare_indices=indices,first=[307,1],
                          cuts=edges,checks=certificates),indent=2))


if __name__=='__main__':
    main()
