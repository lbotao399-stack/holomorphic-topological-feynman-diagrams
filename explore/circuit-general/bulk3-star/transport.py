"""Exact fixed-pole star transfer on the three-dimensional five-loop graph census."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial
from operator import itemgetter
from pathlib import Path
import json
import sys

from flint import fmpq

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path[:0] = [str(BASE / name) for name in ('five-loop-completion', 'twistor-wheel-periods')]
from bulk3_periods import Bulk3Periods, encoded, polynomial_record, Graph
from current_relations import CurrentRelations
from chain_currents import ChainCurrentPeriods
from planned_cases import candidate_trees
from wheel_terms import WheelReduction

ROWS = json.loads((BASE/'fiveloop/enum_d3.json').read_text())['bulk3']


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


@lru_cache(None)
def beta(a, b):
    check(min(a,b) > 0, 'Improper fibre')
    return fmpq(factorial(a-1)*factorial(b-1), factorial(a+b-1))


def clean(p):
    return {e: v for e, v in p.items() if v}


def parallel_pair(edges, values, i, j, q):
    left, right = edges[i], edges[j]
    check(left == right, 'Parallel edge mismatch')
    new = left
    residual = tuple(h for h in range(len(edges)) if h not in (i,j))
    take = itemgetter(*residual)
    result = {}
    for p, v in values.items():
        a, b = p[i], p[j]
        c = a+b-q
        check(0 < c < q, 'Nonconvergent merged edge')
        key = take(p) + (c,)
        factor = beta(q-a,q-b)
        result[key] = result.get(key,0) + factor*v
    return take(edges)+(new,), clean(result)


def shift(p, i, delta):
    return p[:i]+(p[i]+delta,)+p[i+1:]


def power_sum(values, n):
    """Multiply by (x+y+z)^n, proving exact divisibility for every negative step."""
    for _ in range(abs(n)):
        result = {}
        if n > 0:
            for p,v in values.items():
                for i in range(3):
                    u = shift(p,i,1)
                    result[u] = result.get(u,0)+v
        else:
            # Descending synthetic division in x with coefficients in Q[y,z].
            while values:
                leading = max(values)
                check(leading[0] > 1, 'Inexact division by the star perimeter')
                value = values.pop(leading)
                p = shift(leading,0,-1)
                result[p] = value
                for j in (1,2):
                    u = shift(p,j,1)
                    r = values.get(u,0)-value
                    if r:
                        values[u] = r
                    else:
                        values.pop(u,None)
        values = clean(result)
    return values


def star(edges, values, v, q, receipt):
    center = tuple(i for i, e in enumerate(edges) if v in e)
    check(len(center) == 3, 'The eliminated vertex is not trivalent')
    adjacent = [sum(edges[i])-v for i in center]
    sides = tuple(tuple(sorted(e)) for e in combinations(adjacent,2))
    outside = tuple(i for i in range(len(edges)) if i not in center)
    edges = itemgetter(*outside)(edges) + sides
    remote, local = itemgetter(*outside), itemgetter(*center)
    grouped = defaultdict(dict)
    totals = Counter()
    for p,value in values.items():
        a,b,c = local(p)
        grouped[remote(p)][a+b,a+c,b+c] = value
        totals[q-a-b-c] += 1
    result = {}
    for rem, group in grouped.items():
        n = q-sum(next(iter(group)))//2
        for p,value in power_sum(group,n).items():
            check(min(p)>0 and max(p)<q, 'Unexpected triangle powers')
            result[rem+p] = value
    receipt.append(dict(vertex=v, input=len(values), groups=len(grouped), triangle=len(result),
                        perimeter_exponents={str(i): totals[i] for i in sorted(totals)}))
    while len(set(edges)) < len(edges):
        e = next(e for e in edges if edges.count(e)>1)
        i,j = (i for i,f in enumerate(edges) if f == e)
        edges,result = parallel_pair(edges,result,i,j,q)
    receipt[-1]['merged'] = len(result)
    return edges, result


def integrate(edges, poly, q, vertices):
    values = {tuple(int(x)+1 for x in p):v for p,v in poly.terms()}
    edges = tuple(tuple(sorted(e)) for e in edges)
    check(all(sum(p)==5*q and max(p)<q for p in values), 'Wrong degree or edge power')
    receipt = []
    for v in vertices:
        edges,values = star(edges, values, v, q, receipt)
    if len(set(x for e in edges for x in e)) == 5 and len(edges) >= 9:
        from tables import integrate_table
        return integrate_table(edges, values, q), receipt
    wheel = WheelReduction(edges)
    channels = wheel.integrate(((p,Fraction(int(v.p),int(v.q))) for p,v in values.items()),q)
    result = {'1' if k==0 else f'z{k}':v for k,v in channels.items()}
    return result, receipt


def engine(index):
    row = ROWS[index]
    graph = Graph(row['nv'],row['edges'])
    sources = [[0,0,0] for _ in range(8)]+[[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]]
    from minor import SparseEngine
    for _,tree in candidate_trees(graph,sources):
        if index in (114,128,147):
            return Bulk3Periods(row,tree=tree)
        try:
            return SparseEngine(row,tree=tree)
        except OverflowError:
            continue
    raise ArithmeticError('No cycle tree completed the linear minor')
