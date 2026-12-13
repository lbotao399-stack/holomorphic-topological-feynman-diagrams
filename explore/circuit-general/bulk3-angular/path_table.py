"""Reconcile the original inputs, signed period receipts and printed bare table."""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction
from io import StringIO
from itertools import permutations
import json
from math import prod
from pathlib import Path

from path_bare import ROWS, routes, extended, checks, digest


CASES = {
    'V8_1': (69,71,73,76,97),
    'V8_2': (205,206,209,219,223),
    'V8_3': (279,281,283,291,300),
}
COLUMNS = ['1','z3','z5','z3*z3','z7']


def witness(rows,indices):
    matrix = []
    for i in indices:
        assert ROWS[i]['edges'][14:]==[[7,11],[10,11]]
        assert ROWS[i]['S0']==[8,9,10,11]
        matrix.append([Fraction(rows[i]['channels'].get(c,'0')) for c in COLUMNS])
    value = sum((-1)**sum(x>y for k,x in enumerate(p) for y in p[k+1:])*
                prod(matrix[k][j] for k,j in enumerate(p)) for p in permutations(range(5)))
    assert value
    return dict(indices=indices,determinant=str(value))


def receipt(folder,i,route):
    row = json.loads((folder/f'{i}.json').read_text())
    assert row['index']==i and digest(row['route'])==digest(route)
    data,record = json.loads((folder/f'{i}.scalar.json').read_text())
    assert all(row[k]==v for k,v in data.items())
    assert row['scalar_terms']==len(record['terms']) and row['scalar_sha256']==digest(record)
    assert len(row['tree'])==11 and len(row['density_checks'])==2
    assert record['q']==8 and record['denominator']>0 and row['diagonal_terms']==0
    assert record['terms']==sorted(record['terms'])
    plane = json.loads((folder/f'{i}.plane.json').read_text())
    assert row['plane_rows']==len(plane) and row['plane_sha256']==digest(sorted(plane))
    return dict(row,original_edges=ROWS[i]['edges'],target=record['target'],
                scalar_denominator=record['denominator'])


def build(rows):
    assert list(rows)==sorted(rows)
    final = list(rows.values())
    test = checks(final)
    assert test['row_rank']==5 and all(test['signs'])
    stats = {}
    for core,ids in CASES.items():
        selected = [r for i,r in rows.items() if ROWS[i]['core']==core]
        if not selected:
            continue
        stats[core] = dict(size=len(selected),pair=witness(rows,ids),
                           targets=dict(Counter(r['target'] for r in selected)),
                           series_terms=sum(r['series_terms'] for r in selected),
                           scalar_terms=sum(r['scalar_terms'] for r in selected),
                           plane_terms=sum(r['plane_rows'] for r in selected))
    answer = dict(families=stats,columns=COLUMNS,check=test)
    lines = [json.dumps(r,sort_keys=True,separators=(',',':')) for r in final]
    out = json.dumps(answer,indent=2)[:-2]+',\n  "rows": [\n'+',\n'.join(lines)+'\n  ]\n}\n'
    assert json.loads(out)['rows']==final
    buf = StringIO()
    writer = csv.writer(buf,lineterminator='\n')
    writer.writerow(['index','core','target','sign',*COLUMNS])
    for (i,r),sgn in zip(rows.items(),test['signs'],strict=True):
        writer.writerow([i,ROWS[i]['core'],r['target'],sgn,*[r['channels'].get(k,0) for k in COLUMNS]])
    return out,buf.getvalue(),stats


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path,nargs='?',help='Check all generated stages as well')
    parser.add_argument('--other',action='store_true')
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    base = Path(__file__).parent/('more_bare' if args.other else 'path_bare')
    table = extended() if args.other else routes()
    if args.archive is None:
        assert not args.write
        rows = {r['index']:r for r in json.loads(base.with_suffix('.json').read_text())['rows']}
        for i,r in rows.items():
            assert r['original_edges']==ROWS[i]['edges'] and digest(r['route'])==digest(table[i])
    else:
        rows = {i:receipt(args.archive,i,table[i]) for i in sorted(table)}
    assert rows.keys()==table.keys()
    raw,printed,summary = build(rows)
    for ext,text in [('.json',raw),('.csv',printed)]:
        file = base.with_suffix(ext)
        if args.write:
            file.write_text(text)
        else:
            assert file.read_text()==text
    print(json.dumps(summary,indent=2))
