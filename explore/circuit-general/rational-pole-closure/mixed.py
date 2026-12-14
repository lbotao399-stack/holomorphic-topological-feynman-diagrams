"""Finite low-level sizes for all three mixed odd-arm contact families."""
from itertools import combinations, product
from math import comb
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/'five-d-cs-costello/order-six/six-core/two.json'


def tests(edges):
    """Every strict subset inequality, and the smaller cyclic-flat list for enumeration."""
    vertices = set(x for e in edges for x in e)
    assert len(edges) == 9 and len(vertices) == 6
    ranks = {}
    for h in range(10):
        for indices in combinations(range(9),h):
            colour = {x:x for x in vertices}
            for i in indices:
                a,b = (colour[x] for x in edges[i])
                colour = {k:a if c == b else c for k,c in colour.items()}
            ranks[frozenset(indices)] = h-6+len(set(colour.values()))
    out = []
    for ids,r in ranks.items():
        if not r or len(ids) == 9:
            continue
        if any(ranks[ids-{i}] == r for i in ids):
            continue
        if any(ranks[ids|{i}] > r for i in range(9) if i not in ids):
            continue
        out.append((tuple(sorted(ids)),r))
    return [(tuple(sorted(v)),r) for v,r in ranks.items() if 0 < len(v) < 9],out


def count(twice, reduced):
    """Enumerate the first two positions in blocks. The ninth follows by homogeneity."""
    if twice == 1:
        return 0
    m = twice//2
    x = 2*(1+np.indices((m,)*6,dtype=np.int16).reshape(6,-1))
    residual = 4*twice-x.sum(axis=0,dtype=np.int16)
    keep = np.ones(x.shape[1],dtype=bool)
    constraints = []
    for ids,h in reduced:
        a = sum(x[i-2] for i in ids if 2 <= i < 8) - twice*h
        if 8 in ids:
            a = a+residual
        j,k = int(0 in ids)-int(8 in ids),int(1 in ids)-int(8 in ids)
        if not j and not k:
            keep &= a > 0
        else:
            constraints.append((a,j,k))
    out = 0
    for u,v in product(range(1,twice,2),repeat=2):
        valid = keep & (residual-u-v > 0) & (residual-u-v < twice)
        for a,j,k in constraints:
            valid &= a+j*u+k*v > 0
        out += int(np.count_nonzero(valid))
    return out


def main():
    rows = {}
    for index,problem in json.loads(DATA.read_text()).items():
        exhaustive, reduced = tests(problem['edges'])
        assert len(exhaustive) == 510
        vertices = []
        for row in problem['rows']:
            a = row[0]
            assert len(a) == 9 and sum(a) == 52
            assert [v%2 for v in a] == [1,1]+[0]*7
            assert all(sum(a[i] for i in ids) > 13*h for ids,h in exhaustive)
            vertices.append(tuple(a))
        assert len(vertices) == len(set(vertices))
        sizes = [count(twice,reduced) for twice in range(1,18,2)]
        rows[index] = dict(cyclic_flats=len(reduced), known=len(vertices), low=sizes,
                           R=sum(sizes), box=[sum((-1)**(k-i)*comb(9,k-i)*sizes[i]
                              for i in range(k+1)) for k in range(9)])
    print(json.dumps(rows,indent=2))


if __name__ == '__main__':
    main()
