"""Certify signs, separation, exact ranking and the labelled scope of the angular table."""
from collections import Counter
from fractions import Fraction
import json
from math import comb
from pathlib import Path

from routes import ROWS, build


def read(name):
    return json.loads((Path(__file__).parent/name).read_text())


def zeta(s):
    # 1/(1+x) = sum_{m<D} (1-x)^m/2^(m+1) plus a positive tail <=2^-D.
    depth = 240
    factor = Fraction(2**(s-1),2**(s-1)-1)
    # Reverse the two finite sums. No alternating floating-point summation.
    total = sum(Fraction((-1)**j * sum(comb(k,j) << (depth-1-k) for k in range(j,depth)),
                         (j+1)**s << depth) for j in range(depth))
    return factor*total, factor*(total+Fraction(1,2**depth))


def certify():
    cuts = build()['routes']
    values = {}
    for archive in ('path_bare.json','more_bare.json'):
        for line in read(archive)['rows']:
            i = line['index']
            assert i not in values and line['original_edges'] == ROWS[i]['edges']
            values[i] = line['channels']
    assert len(values)==168
    for i in (236,286,288,307):
        row = read(('direct_' if i==307 else 'bare_')+f'{i}.json')
        assert i not in values and row['original']['edges'] == ROWS[i]['edges']
        values[i] = row['bare_coefficient']
    assert set(values)=={i for i,r in cuts.items() if r['bare_gap']}
    zeros = sorted(cuts.keys()-values.keys())
    assert zeros == [176,191,194,220,224,230,237,238]
    bounds = {'1':(1,1), **{'z'+str(s):zeta(s) for s in (3,5,7)}}
    bounds['z3*z3'] = tuple(t*t for t in bounds['z3'])
    scale = 2**180
    cells = []
    signs = {}
    for i,data in sorted(values.items()):
        pairs = [[Fraction(c)*t for t in bounds[k]] for k,c in data.items()]
        a,b = sum(map(min,pairs)),sum(map(max,pairs))
        assert b<0 or a>0
        signs[i] = 1 if a>0 else -1
        if b<0:
            a,b = -b,-a
        cell = int(scale*a)
        assert 0 < cell <= scale*a <= scale*b < cell+1
        cells.append((cell,i))
    cells.sort()
    gaps = [(b-a-1,i,j) for (a,i),(b,j) in zip(cells,cells[1:])]
    minimum = min(gaps)
    assert minimum[0]>0
    return dict(zeros=zeros, count=len(values), sign_counts=Counter(signs.values()),
                denominator=str(scale), minimum_gap=minimum, cell_columns=['index','sign','floor'],
                increasing_magnitude=[[i,signs[i],str(a)] for a,i in cells])


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
