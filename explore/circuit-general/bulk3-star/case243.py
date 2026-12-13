"""Exact first currents on graph 243 using a smaller cycle-tree minor and integer groups."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import factorial
from operator import itemgetter
from resource import getrusage, RUSAGE_SELF

from transport import (HERE, ROWS, ChainCurrentPeriods, CurrentRelations, check, encoded,
                       polynomial_record, power_sum)
from minor import SparseEngine
from tables import complete

TREE = (0,1,2,4,7,8,9,10,11,13,15)
ORDER = (0,4,5)


def scaled_weights(poly,q,denominator):
    # Iterate by index. FLINT terms() builds two lists before zipping.
    for k in range(len(poly)):
        p,v = poly.monomial(k),poly.coefficient(k)
        powers = bytes(int(k)+1 for k in p)
        check(sum(powers)==5*q and max(powers)<q, 'Wrong homogeneity or edge power')
        numerator, remainder = divmod(denominator*int(v.p),int(v.q))
        check(not remainder, 'Unexpected chain denominator')
        yield powers,numerator


def consume(values):
    while values:
        yield values.popitem()


def eliminate(edges, stream, center, q, denominator, *, parallel):
    arms = tuple(i for i,e in enumerate(edges) if center in e)
    check(len(arms)==3, 'Expected three arms')
    neighbors = [sum(edges[j])-center for j in arms]
    sides = tuple(tuple(sorted(e)) for e in combinations(neighbors,2))
    outer = itemgetter(*(j for j in range(len(edges)) if j not in arms))
    local = itemgetter(*arms)
    expanded = outer(edges)+sides
    groups = defaultdict(dict)
    totals = Counter()
    for p,x in stream:
        a,b,c = local(p)
        groups[bytes(outer(p))][a+b,a+c,b+c] = x
        totals[q-a-b-c] += 1
    count = len(groups)
    repeated = [e for e in set(expanded) if expanded.count(e)>1]
    check(len(repeated)==int(parallel), 'Unexpected parallel bundle')
    if repeated:
        link, = repeated
        i,j = (r for r,e in enumerate(expanded) if e==link)
        other = itemgetter(*(r for r in range(len(expanded)) if r not in (i,j)))
        edges = other(expanded)+(link,)
        scale = factorial(q-1)
        denominator *= scale
        factors = {(a,b):factorial(q-a-1)*factorial(q-b-1)*(scale//factorial(2*q-a-b-1))
                   for a in range(1,q) for b in range(1,q) if a+b>q}
    else:
        edges = expanded
    result = {}
    triangle = 0
    while groups:
        outside,g = groups.popitem()
        exponent = q-sum(next(iter(g)))//2
        partial = power_sum(g,exponent)
        triangle += len(partial)
        for p,x in partial.items():
            check(0<min(p) and max(p)<q, 'Wrong triangle powers')
            key = outside+bytes(p)
            if repeated:
                a,b = key[i],key[j]
                check(a+b>q,'Nonpositive parallel power')
                merged = bytes(other(key))+bytes((a+b-q,))
                result[merged] = result.get(merged,0)+x*factors[a,b]
            else:
                result[key] = x
    if repeated:
        for p in [p for p,x in result.items() if not x]:
            del result[p]
    record = dict(vertex=center,input=sum(totals.values()),groups=count,triangle=triangle,
                  perimeter_exponents={str(i):totals[i] for i in sorted(totals)},merged=len(result))
    return edges,result,denominator,record


def integrate(edges,poly,q):
    # Only the three nonsingleton chains can introduce factorial denominators.
    denominator = factorial(q-1)**3
    stream = scaled_weights(poly,q,denominator)
    edges = tuple(tuple(sorted(e)) for e in edges)
    steps = []
    for v in ORDER:
        edges,result,denominator,record = eliminate(edges,stream,v,q,denominator,parallel=v in (0,5))
        steps.append(record)
        stream = consume(result)
        print('center',v,len(result),'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
    key,table = complete(edges,q)
    weights = Counter()
    for p,x in stream:
        weights[key(tuple(p))] += x
    answer = Counter()
    for p,x in weights.items():
        if x:
            factor = Fraction(x,denominator)
            for channel,c in table[p].items():
                answer[channel] += factor*c
    return {k:x for k,x in answer.items() if x},steps


def calculate():
    row = ROWS[243]
    obj = SparseEngine(row, tree=TREE)
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    relations = CurrentRelations(row)
    records = []
    def evaluate(poly, q, j=None):
        print('slot',j,'terms',len(poly),flush=True)
        value,steps = integrate(obj._core,poly,q)
        records.append(dict(index=j,pole=q,steps=steps,value=encoded(value)))
        print('value',j,encoded(value),'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
        return value
    bare = evaluate(chain.base,8)
    check(relations.bare_forced_zero and not bare,'Bare symmetry failed')
    independent = {j:evaluate(chain.numerator(*divmod(j,3)),9,j) for j in relations.free}
    values = relations.reconstruct(bare, independent)
    relations.check(bare,values)
    result = dict(index=243, original=row, cycle_tree=TREE, star_order=ORDER,
                  density_checks=obj.density_checks, original_numerator=polynomial_record(obj._bare),
                  bare_coefficient=encoded(bare), scalar_sums=records,
                  first_current_coefficients=[[encoded(x) for x in edge] for edge in values],
                  relation_count=len(relations.rows), relation_rank=relations.rank)
    return json.loads(json.dumps(result))


def check_current(record):
    from transport import integrate as rational_transfer
    tree = (0,1,2,4,7,8,9,11,12,13,15)
    obj = SparseEngine(ROWS[243],tree=tree)
    check(record['original_numerator']==polynomial_record(obj._bare), 'Changed original polynomial')
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    poly = chain.numerator(15,2)
    del chain
    value,steps = rational_transfer(obj._core,poly,9,(5,4,0))
    check(encoded(value)==record['first_current_coefficients'][15][2], 'Independent current mismatch')
    print('Alternate current',encoded(value),steps)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--write', action='store_true')
    modes.add_argument('--check-current', action='store_true')
    args = parser.parse_args()
    path = HERE/'graph_243.json'
    if args.check_current:
        check_current(json.loads(path.read_text()))
        raise SystemExit(0)
    result = calculate()
    if args.write:
        path.with_suffix('.tmp').write_text(json.dumps(result,indent=2)+'\n')
        path.with_suffix('.tmp').replace(path)
    else:
        check(result==json.loads(path.read_text()),'Graph 243 does not match')
