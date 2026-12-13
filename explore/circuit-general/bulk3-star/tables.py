"""Read-only contractions against the checked dual prism and complete-graph tables."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE/name) for name in ('period-dispatch', 'five-loop-prism-currents')]
from k5_bridge import K5Lookup
from prism_currents import PRISM, canonical, check_cut


@lru_cache(maxsize=1)
def prism_table(q):
    data = json.loads((BASE / f'assembly/tables/prism_q{q}.json').read_text())
    if list(map(tuple,data['edges'])) != list(PRISM) or int(data['q']) != q:
        raise ArithmeticError('Wrong dual table')
    return {tuple(a):v for a,v in data['values']}


def dual(edges, q):
    degree = Counter(x for e in edges for x in e)
    u,v = sorted(x for x in degree if degree[x] == 3)
    a,b,c = sorted(x for x in degree if degree[x] == 4)
    ids = [edges.index(tuple(sorted(e))) for e in
           ((u,a),(u,c),(u,b),(v,a),(v,c),(v,b),(c,a),(a,b),(b,c))]
    def key(p):
        f = tuple(q-p[j] for j in ids)
        check_cut(f,q)
        return canonical(f)
    return key, prism_table(q)


@lru_cache(maxsize=1)
def complete(edges,q):
    instance = K5Lookup(edges,q)
    return instance.key, instance.values


def integrate_table(edges, values, q):
    key, data = (dual if len(edges)==9 else complete)(edges,q)
    grouped = Counter()
    for p,c in values.items():
        grouped[key(p)] += c
    result = Counter()
    for k,v in grouped.items():
        for w,coefficient in data[k].items():
            result[w] += Fraction(int(v.p),int(v.q))*Fraction(coefficient)
    return {w: v for w,v in result.items() if v}
