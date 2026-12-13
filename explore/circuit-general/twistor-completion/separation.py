"""Exact order, nonvanishing and period coefficients of the 555 physical values."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from flint import fmpq_mat, fmpq

import table

HERE = Path(__file__).resolve().parent
DEN = 2**72
TERMS = 112


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def zeta(s):
    row = [Q(1,i**s) for i in range(1,TERMS+1)]
    partial = Q()
    for k in range(1,TERMS+1):
        require(0 < row[0] <= 1, "Positive finite difference")
        partial += row[0]/(2**k)
        row = [a-b for a,b in zip(row,row[1:])]
    factor = 1 - Q(1,2**(s-1))
    return partial/factor, (partial+Q(1,2**TERMS))/factor


def certify(rows):
    routes = json.loads((HERE/'routes.json').read_text())['routes']
    zero = {row['index'] for row in map(json.loads, (
        HERE.parent/'fiveloop/source_rank/density_certificates.jsonl'
    ).read_text().splitlines()) if row['family']=='twistor' and row['density_status']=='zero'}
    bounds = {s:zeta(s) for s in (3,5,7)}
    values, counts, basis = [], [Counter() for _ in range(4)], [[] for _ in range(4)]
    require(len(rows)==len({r['index'] for r in rows}) and len(zero)==22, "Census or zero witnesses")
    for row in rows:
        index = row['index']
        r = routes[index]
        k = r['minimum']
        require(r['index']==index and row['core']==r['core'], "Graph order")
        c = {int(w):Q(x) for w,x in row['channels'].items()}
        require(set(c)=={0,3,5,7}, "Missing channel")
        if index in zero:
            require(not any(c.values()), "A zero density integrated to a nonzero value")
            counts[k]["zero"] += 1
            continue
        require({s for s in c if c[s]}==set((0,3,5,7)[:k+1]),
                f"Unexpected coefficient pattern at {index}")
        lo = hi = c[0]
        for w,(a,b) in bounds.items():
            lo += c[w]*(a if c[w]>=0 else b)
            hi += c[w]*(b if c[w]>=0 else a)
        low, high = lo*DEN//1, -((-hi*DEN)//1)
        require(low*high > 0, f"Sign not separated at {index}")
        counts[k]["positive" if low>0 else "negative"] += 1
        values.append((min(abs(low),abs(high)),max(abs(low),abs(high)),index,low,high))
        if len(basis[k]) < k+1:
            trial = basis[k]+[(index,[fmpq(str(c[w])) for w in (0,3,5,7)[:k+1]])]
            if fmpq_mat([v for _,v in trial]).rank()==len(trial):
                basis[k]=trial
    values.sort()
    gaps = [(v[0]-u[1], u[2],v[2]) for u,v in zip(values,values[1:])]
    require(min(gaps)[0]>0, "Absolute values not separated")
    require(all(len(b)==k+1 for k,b in enumerate(basis)), "Period ranks")
    rows_text = 'index,lower_numerator,upper_numerator\n'+''.join(
        f'{index},{low},{high}\n' for _,_,index,low,high in values)
    return dict(total=len(rows),zero_indices=sorted(zero),nonzero=len(values),
                pair_comparisons=comb(len(values),2),euler_terms=TERMS,
                denominator=str(DEN),minimum_absolute_lower_numerator=str(values[0][0]),
                minimum_separation_lower_numerator=str(min(gaps)[0]),
                minimum_bound_pair=list(min(gaps)[1:]),
                counts_by_minimum=[dict(counter) for counter in counts],
                period_minors=[dict(graphs=[i for i,_ in b],
                    determinant=str(fmpq_mat([v for _,v in b]).det())) for b in basis],
                intervals_sha256=sha256(rows_text.encode()).hexdigest()), rows_text


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = table.build()
    require([r['index'] for r in rows]==list(range(555)), "Incomplete historical table")
    require(rows==json.loads((HERE/"kernels.json").read_text()), "Historical record mismatch")
    require(table.csv_table(rows)==(HERE/"kernels.csv").read_text(), "Historical CSV mismatch")
    result, intervals = certify(rows)
    path, csv = HERE/"separation.json", HERE/"intervals.csv"
    if args.write:
        path.write_text(json.dumps(result,indent=2)+"\n")
        csv.write_text(intervals)
    elif result!=json.loads(path.read_text()) or csv.read_text()!=intervals:
        raise ArithmeticError("Separation certificate changed")
    print(result["nonzero"], "nonzero historical values with distinct absolute values")
    print(result["counts_by_minimum"])
