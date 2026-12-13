"""Full original bare and first-current integration by the angular routes."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from math import comb, lcm
import os
import sys

from glue import target_record
from routes import BASE, ROWS, build

os.environ.setdefault('SV_WMAX','9')
sys.path[:0] = [str(BASE/'bulk3-star'),str(BASE/'zigzag-angular')]
from transport import (ChainCurrentPeriods, CurrentRelations, check, encoded,
                       engine, polynomial_record, star)
from minor import SparseEngine
from v7 import backend, digest, finish
from flint import fmpq, fmpq_mat

TREES = {307: (0,1,2,4,5,6,8,10,12,13,14)}


def scalar(obj,route,poly,q):
    """Apply each star before duality. Retain every original coefficient."""
    weights = {tuple(int(x)+1 for x in powers):value for powers,value in poly.terms()}
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    steps = []
    for v in route['centers']:
        edges,weights = star(edges,weights,v,q,steps)
    check(tuple(sorted(edges))==route['edges'],'Wrong terminal')
    order = tuple(edges.index(e) for e in route['edges'])
    denominator = lcm(*(int(v.q) for v in weights.values()))

    def terms():
        for powers,v in weights.items():
            c,r = divmod(int(v.p)*denominator,int(v.q))
            check(not r,'Nonintegral scaled coefficient')
            yield tuple(powers[j] for j in order),c

    rec = target_record(route,q,terms(),denominator)
    return rec,steps


def evaluate(rec):
    layout = {'V7_3':67,'V7_2':68}[rec['target']]
    rows = backend(layout).from_record(rec)
    return finish(rows,layout,{})


def certify(values):
    # Euler acceleration of the eta series. All forward differences are
    # positive and bounded by one, by the integral for reciprocal powers.
    depth = 96
    limits = {'1':(Fraction(1),Fraction(1))}
    for s in (3,5,7):
        scale = 1-Fraction(1,2**(s-1))
        lower = sum(Fraction((-1)**k*comb(n,k),2**(n+1)*(k+1)**s)
                    for n in range(depth) for k in range(n+1))/scale
        limits['z'+str(s)] = lower,lower+1/(scale*2**depth)
    limits['z3*z3'] = tuple(x*x for x in limits['z3'])
    signs = []
    for entry in values:
        low = sum(min(c*t for t in limits[k]) for k,c in entry.items())
        high = sum(max(c*t for t in limits[k]) for k,c in entry.items())
        check(low>0 or high<0 or low==high==0,'Increase sign precision')
        signs.append(1 if low>0 else -1 if high<0 else 0)
    def exact(x):
        return fmpq(x.numerator,x.denominator)
    matrix = fmpq_mat([[exact(row.get(key,Fraction(0))) for key in limits] for row in values])
    return dict(depth=depth,signs=signs,columns=list(limits),row_rank=matrix.rref()[1])


def solve(index, *, bare_only=False, evaluator=evaluate):
    route = build()['routes'][index]
    row = ROWS[index]
    check(route['core'] in ('V8_2','V8_3'),'Expected a seven-vertex target')
    check(row['S0']==[8,9,10,11], 'Source sites changed')
    obj = SparseEngine(row, tree=TREES[index]) if index in TREES else engine(index)
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    rel = CurrentRelations(row)
    entries = []

    def moment(slot=None):
        poly,q = (chain.base,8) if slot is None else (chain.numerator(*divmod(slot,3)),9)
        rec,steps = scalar(obj,route,poly,q)
        entry = dict(slot=slot,q=q,series_terms=len(poly),steps=steps,target=rec['target'],
                     scalar_terms=len(rec['terms']),denominator=rec['denominator'],
                     scalar_sha256=digest(dict(rec,terms=sorted(rec['terms']))))
        print(index,slot,'scalar terms',entry['scalar_terms'],file=sys.stderr,flush=True)
        answer = evaluator(rec)
        check(answer['diagonal_terms']==0,'Unresolved diagonal')
        check(set(answer['channels'])<={'1','z3','z5','z3*z3','z7'},'Unexpected period channel')
        entry.update(answer)
        entries.append(entry)
        print(index,slot,'channels',entry['channels'],file=sys.stderr,flush=True)
        return {key:Fraction(x) for key,x in answer['channels'].items()}

    bare = moment()
    check(not (rel.bare_forced_zero and bare),'Signed zero failed')
    result = dict(index=index,original=row,cycle_tree=obj.tree,
                  original_numerator=polynomial_record(obj._bare),
                  density_checks=obj.density_checks,route=route,
                  bare_coefficient=encoded(bare),integrations=entries)
    values = [bare]
    if not bare_only:
        free = {j:moment(j) for j in rel.free}
        vectors = rel.reconstruct(bare,free)
        check(len(vectors)==16 and all(len(x)==3 for x in vectors),'Incomplete tensor')
        rel.check(bare,vectors)
        values.extend(c for x in vectors for c in x)
        result.update(first_current_coefficients=[[encoded(c) for c in x] for x in vectors],
                      independent_slots=rel.free,equations=len(rel.rows),rank=rel.rank,
                      automorphisms=len(rel.automorphisms))
    result['exact_checks'] = certify(values)
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int)
    parser.add_argument('--bare',action='store_true')
    args = parser.parse_args()
    print(json.dumps(solve(args.index,bare_only=args.bare),indent=2))
