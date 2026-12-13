"""Exact bare and original first-current calculation on bulk3 graph 286."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import sys

from direct import (ROWS, ChainCurrentPeriods, CurrentRelations, SparseEngine,
                    build, certify, check, digest, encoded, finish, scalar)
import paired

HERE = Path(__file__).resolve().parent


def solve(export=None):
    bare_case = json.loads((HERE/'bare_286.json').read_text())
    route, row = build()['routes'][286],ROWS[286]
    check(row==bare_case['original'],'Wrong graph')
    obj = SparseEngine(row,tree=tuple(bare_case['cycle_tree']))
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    rel = CurrentRelations(row)
    check(rel.free==[17,34,35,46,47],'Unexpected free entries')
    # Reuse exact spectral polynomials across these four integrals.
    paired.numerator = lru_cache(maxsize=2048)(paired.numerator.__wrapped__)
    results = []

    def save(name,value):
        if export is not None:
            path = export/(name+'.json')
            path.write_text(json.dumps(value,separators=(',',':')))

    def integrate(slot):
        q = 8 if slot is None else 9
        name = 'v8bare286' if slot is None else 'v8first286_'+str(slot)
        poly = chain.base if slot is None else chain.numerator(*divmod(slot,3))
        rec,steps = scalar(obj,route,poly,q)
        metadata = dict(slot=slot,q=q,series_terms=len(poly),steps=steps,target=rec['target'],
                        scalar_terms=len(rec['terms']),denominator=rec['denominator'],
                        scalar_sha256=digest(dict(rec,terms=sorted(rec['terms']))))
        check(rec['target']=='V7_2','Wrong route')
        save(name,rec)
        print(name,len(rec['terms']),'scalar terms',file=sys.stderr,flush=True)
        rows = paired.from_record(rec)
        save(name+'rows',rows)
        finish(rows,68,metadata)
        check(metadata['diagonal_terms']==0,'Unresolved diagonal')
        print(name,metadata['channels'],file=sys.stderr,flush=True)
        results.append(metadata)
        return {key:Fraction(x) for key,x in metadata['channels'].items()}

    bare = integrate(None)
    check(encoded(bare)==bare_case['bare_coefficient'],'Changed bare value')
    check(json.loads(json.dumps(results))==bare_case['integrations'],'Bare replay failed')
    free = {j:integrate(j) for j in rel.free if j!=47}
    # At edge 10 -> 11 the last unit-frame direction is its own dipole.
    check(row['edges'][15]==[10,11] and row['S0']==[8,9,10,11],'Wrong dipole')
    free[47] = {k:v*Fraction(3,8) for k,v in bare.items()}
    values = rel.reconstruct(bare,free)
    rel.check(bare,values)
    check(len(values)==16 and all(len(y)==3 for y in values),'Incomplete current tensor')
    result = dict(bare_case,integrations=results,
                  first_current_coefficients=[[encoded(c) for c in x] for x in values],
                  independent_slots=rel.free,equations=len(rel.rows),rank=rel.rank,
                  automorphisms=len(rel.automorphisms),dipole_slot=47,dipole_multiplier='3/8',
                  exact_checks=certify([bare]+[c for v in values for c in v]))
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--export',type=Path,help='Optional directory for intermediate records')
    args = parser.parse_args()
    print(json.dumps(solve(args.export),indent=2))
