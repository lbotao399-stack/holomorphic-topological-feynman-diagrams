"""Evaluate full original five-loop bare coefficients and first-current tensors."""
from argparse import ArgumentParser
import json

from transport import (HERE, BASE, ROWS, ChainCurrentPeriods, CurrentRelations,
                       engine, encoded, polynomial_record, check, integrate)

W4 = (114,128,147)
W5 = (78,83,99,104,110,119,125,132,137)
PRISM_DUAL = (85,94,145,153)
K5 = (218,242,243,317,318,319)
STARS = {i: (0,4,6) for i in W4}
STARS.update({i: (0,6) for i in W5})
STARS.update({i: (0,4,5) for i in PRISM_DUAL + K5[:3]})
STARS.update({i: (1,2,3) for i in K5[3:]})


def solve(i, currents, tree=None):
    row = ROWS[i]
    check(row['S0']==[8,9,10,11], 'Wrong source frame')
    route = STARS[i]
    check(not any(v in e and max(e) >= 8 for v in route for e in row['edges']),
          'A star touches a source chain')
    if tree is None:
        obj = engine(i)
    else:
        from minor import SparseEngine
        obj = SparseEngine(row, tree=tree)
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    relations = CurrentRelations(row)
    records = []
    def evaluate(poly, q, index=None):
        answer, steps = integrate(obj._core,poly,q,route)
        records.append(dict(index=index, pole=q, steps=steps, value=encoded(answer)))
        print(i, index, 'terms', len(poly), steps[-1]['merged'],flush=True)
        return answer
    bare = evaluate(chain.base,8)
    check(not (bare and relations.bare_forced_zero), 'Forbidden bare value')
    result = dict(index=i, original=row, cycle_tree=obj.tree, star_order=route,
                  density_checks=obj.density_checks, original_numerator=polynomial_record(obj._bare),
                  bare_coefficient=encoded(bare), scalar_sums=records)
    if currents:
        independent = {j: evaluate(chain.numerator(*divmod(j,3)),9,j) for j in relations.free}
        values = relations.reconstruct(bare, independent)
        relations.check(bare,values)
        result.update(first_current_coefficients=[[encoded(x) for x in edge] for edge in values],
                      relation_count=len(relations.rows), relation_rank=relations.rank)
    return json.loads(json.dumps(result))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('indices', type=int, nargs='*')
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--bare', action='store_true')
    args = parser.parse_args()
    if args.write and not args.indices:
        parser.error('Select the graph indices to write')
    for i in args.indices or sorted(k for k in STARS if (HERE/f'graph_{k:03}.json').exists()):
        path = HERE / f'graph_{i:03}.json'
        previous = json.loads(path.read_text()) if path.exists() else {}
        full = 'first_current_coefficients' in previous
        if args.bare and full and args.write:
            parser.error('Refusing to overwrite a complete current tensor with just its bare value')
        # The integer route on large wheels partitions by unchanged
        # powers. It rechecks the archived bare polynomial and transfer.
        if i in W5 and previous and (args.write or full) and not args.bare:
            from compact_w5 import solve_compact
            result = solve_compact(previous)
        elif i == 243 and not args.bare:
            from case243 import calculate
            result = calculate()
        else:
            result = solve(i, (args.write or full) and not args.bare, previous.get('cycle_tree'))
        if args.write:
            if previous:
                check(previous['original']==result['original'] and
                      previous['bare_coefficient']==result['bare_coefficient'],
                      'The original graph or its bare result changed')
            path.with_suffix('.tmp').write_text(json.dumps(result,indent=2)+'\n')
            path.with_suffix('.tmp').replace(path)
        elif args.bare and full:
            previous['scalar_sums'] = previous['scalar_sums'][:1]
            check(all(previous[k]==v for k,v in result.items()), 'The bare record changed')
        elif previous != result:
            raise ArithmeticError('The exact receipt changed.')
        print('complete',i,result['bare_coefficient'],flush=True)


if __name__ == '__main__':
    main()
