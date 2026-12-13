"""Assemble the historical two-dimensional table and certify its strict comparisons."""
from argparse import ArgumentParser
from fractions import Fraction
from math import comb, floor, ceil
from pathlib import Path
import csv
import json
import sys

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
FIVE = HERE.parent / 'fiveloop'
sys.path.insert(0, str(FIVE/'source_rank'))
from check import input_cases, classify

CHANNELS = ('1', 'z3', 'z5', 'z3*z3', 'z7')
WITNESSES = (49, 51, 53, 54, 58)
DEN = 2**96


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def zeta_bounds(power, count=160):
    # Euler transform. The m-th forward difference in the alternating sign
    # convention is the integral of (1-x)^m against a probability measure.
    coefficients = [sum((-1)**j*comb(m, j)*2**(count-m-1)
                        for m in range(j, count)) for j in range(count)]
    total = sum(Fraction(c, (j+1)**power) for j, c in enumerate(coefficients))
    scale = Fraction(1, 2**count-2**(count+1-power))
    return total*scale, (total+1)*scale


def bounds():
    values = {f'z{k}': zeta_bounds(k) for k in (3,5,7)}
    values['1'] = (1, 1)
    values['z3*z3'] = tuple(x*x for x in values['z3'])
    return values


def enclose(data, values):
    low, high = Fraction(), Fraction()
    for key, number in data.items():
        pair = [Fraction(number)*x for x in values[key]]
        low += min(pair)
        high += max(pair)
    return [floor(low*DEN), ceil(high*DEN)]


def build():
    archive = {}
    duplicates = []
    graph = {i:(g,s) for family,i,g,s in input_cases() if family=='D2'}
    require(set(graph)==set(range(70)), 'Census keys')
    for name in ('run_d2.jsonl', 'run_d2_w2.jsonl'):
        for line in (FIVE/name).read_text().splitlines():
            row = json.loads(line)
            i = row['index']
            g,s = graph[i]
            require(row['sources']==s and row['edges']==list(map(list,g.edges)), ('Labels',i))
            if i in archive:
                require(row['K']==archive[i] and row['K'] is not None, ('Overlap',i))
                duplicates.append(i)
            archive[i] = row['K']
    require(len(duplicates)==10 and len(archive)==61 and
            sorted(i for i,k in archive.items() if k is None)==[49,57,66], 'Historical logs')
    values = {i:('original',k) for i,k in archive.items() if k is not None}
    status, proof = classify(*graph[50],50)
    require(status=='zero' and proof['resistance_shift']==[1,0,0,0,-1,0,0,0,0,0,0], 'Graph 50')
    values[50] = ('zero density',{})
    fresh = []
    for family, path in [('K33+e', HERE.parent/'three-stars'/'kernels.json'),
                         ('Z5', HERE/'z5.json')]:
        fresh.extend((family,r) for r in json.loads(path.read_text())['cases'])
    for i in (66,67,68):
        row = json.loads((HERE/f'case_{i}.json').read_text())
        require(row['index']==i, 'Seven-vertex key')
        fresh.append((row['core'],row))
    for name,row in fresh:
        i = row['index']
        sources = graph[i][1]
        require(i not in values and row['diagonal_terms']==0 and
                [list(map(int,t)) for t in row['sources']]==
                sources+[[-sum(v) for v in zip(*sources)]], ('Source check',i))
        values[i] = name,row['channels']
    require(set(values)==set(graph), 'Coverage')
    limits = bounds()
    rows, ordered, matrix = [], [], []
    for i in range(70):
        g,s = graph[i]
        method,data = values[i]
        require(set(data)<=set(CHANNELS) and all(Fraction(x) for x in data.values()), i)
        matrix.append([data.get(k,'0') for k in CHANNELS])
        sources = s+[[-sum(v) for v in zip(*s)]]
        if i in WITNESSES:
            require(fmpq_mat(sources).rank()==2, ('Source rank', i))
        a,b = enclose(data,limits)
        sign = int(a>0)-int(b<0)
        require(bool(data)==bool(sign) and b-a<=2, ('Interval',i))
        if sign:
            ordered.append((min(abs(a),abs(b)),max(abs(a),abs(b)),i))
        rows.append(dict(index=i, source_table=method, edges=list(map(list,g.edges)),
                         sources=sources, channels=data, sign=sign, interval=[a,b]))
    ordered.sort()
    require(all(a[1]<b[0] for a,b in zip(ordered,ordered[1:])), 'Overlapping magnitudes')
    det = fmpq_mat([matrix[i] for i in WITNESSES]).det()
    zeros = [r['index'] for r in rows if not r['sign']]
    require(det and zeros==[11,23,29,50], 'Period rank or zeros')
    return dict(covered=len(rows), duplicate_indices=sorted(duplicates), ordered_channels=CHANNELS,
                witnesses=WITNESSES, determinant=str(det), interval_denominator=DEN,
                positive=sum(r['sign']>0 for r in rows), negative=sum(r['sign']<0 for r in rows),
                zero_indices=zeros, increasing_nonzero_magnitudes=[t[2] for t in ordered], cases=rows)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--csv',action='store_true')
    result = build()
    if parser.parse_args().csv:
        writer = csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow(['index','source_table',*CHANNELS,'sign'])
        for row in result['cases']:
            writer.writerow([row['index'],row['source_table'],
                             *(row['channels'].get(k,'0') for k in CHANNELS),row['sign']])
    else:
        print(json.dumps(result,indent=2))
