"""Independent polynomial transfer in reverse star order, using FLINT division."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
import json
from math import factorial, prod

from flint import fmpq, fmpq_mpoly_ctx

from solve import HERE, ROWS, STARS, W4, W5, check, encoded, polynomial_record
from minor import SparseEngine
from transport import WheelReduction
from tables import integrate_table


def change_star(edges, values, v, q):
    # Keep one variable per original edge slot, opposite side in each arm slot.
    arms = [i for i,e in enumerate(edges) if v in e]
    check(len(arms) == 3, 'Nontrivalent center')
    neighbors = [sum(edges[j])-v for j in arms]
    ctx = fmpq_mpoly_ctx.get(tuple('x%d' % j for j in range(len(edges))))
    perimeter = sum(ctx.gen(j) for j in arms)
    for i,j in enumerate(arms):
        edges[j] = tuple(sorted(n for h,n in enumerate(neighbors) if h != i))
    groups = defaultdict(dict)
    for powers, value in values.items():
        total = sum(powers[j] for j in arms)
        p = list(powers)
        for j in arms:
            p[j] = total - p[j]
        groups[q-total][tuple(p)] = value
    # Horner evaluation of the entire cleared numerator, with no
    # grouping by the exterior powers or local synthetic division.
    minimum = min(0,min(groups))
    result = ctx.constant(0)
    for n in range(max(groups), minimum-1, -1):
        result *= perimeter
        if n in groups:
            result += ctx.from_dict(groups.pop(n))
    if minimum < 0:
        result, remainder = divmod(result, perimeter**(-minimum))
        check(not remainder, 'Nonzero polynomial remainder')
    values = {tuple(map(int,p)):x for p,x in result.terms()}

    # Integrate each bundle as a whole by its conductance-share simplex.
    unique = sorted(set(edges))
    bundles = [[j for j,f in enumerate(edges) if f==e] for e in unique]
    combined = {}
    fact = [factorial(n) for n in range(4*q)]
    for p,x in values.items():
        positive = [q-a for a in p]
        check(min(positive)>0 and min(p)>0, 'Non-strict edge')
        out = tuple(q-sum(positive[j] for j in ids) for ids in bundles)
        check(min(out)>0, 'Non-strict parallel bundle')
        factor = fmpq(prod(fact[a-1] for a in positive), prod(fact[q-a-1] for a in out))
        combined[out] = combined.get(out,0) + x*factor
    return unique, {p:x for p,x in combined.items() if x}


def bare_weights(obj):
    # Recompute the original series simplex directly, without the
    # adjugate current path used to build the production polynomials.
    coeffs = {}
    for p, x in obj._bare.terms():
        alpha = tuple(sum(int(p[j])+1 for j in c.edges) for c in obj._chains)
        factor = fmpq(prod(factorial(int(a)) for a in p), prod(factorial(a-1) for a in alpha))
        coeffs[alpha] = coeffs.get(alpha,0)+x*factor
    return {p:x for p,x in coeffs.items() if x}


def review(i):
    graph = json.loads((HERE/f'graph_{i:03}.json').read_text())
    check(ROWS[i] == graph['original'], 'Wrong original row')
    obj = SparseEngine(ROWS[i],tree=graph['cycle_tree'])
    check(polynomial_record(obj._bare) == graph['original_numerator'], 'Wrong original numerator')
    check(obj.density_checks == graph['density_checks'], 'Original density checks differ')
    edges = [tuple(sorted(e)) for e in obj._core]
    weights = bare_weights(obj)
    # For W4 also stop on the larger wheel to check the weight-seven cancellation.
    route = (6,0) if i in W4 else tuple(reversed(STARS[i]))
    sizes = [len(weights)]
    for v in route:
        edges, weights = change_star(edges, weights, v, 8)
        sizes.append(len(weights))
    if i in W4 + W5:
        wheel = WheelReduction(edges)
        check(wheel.core == 'W5', 'Missing alternative W5 route')
        channels = wheel.integrate(((p,Fraction(int(v.p),int(v.q))) for p,v in weights.items()), 8)
        value = {'1' if k==0 else f'z{k}':v for k,v in channels.items()}
    else:
        value = integrate_table(tuple(edges), weights, 8)
    check(encoded(value)==graph['bare_coefficient'], 'Alternative bare period disagrees')
    return dict(index=i, route=route, retained_terms=sizes, bare_coefficient=encoded(value))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('indices',type=int,nargs='*')
    args = parser.parse_args()
    for i in args.indices or sorted(STARS):
        if (HERE/f'graph_{i:03}.json').exists():
            print(json.dumps(review(i),sort_keys=True), flush=True)
