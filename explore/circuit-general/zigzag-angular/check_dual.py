"""Check both dual matroids, the single-valued coefficient ring and level-three values."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import factorial, prod
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'graphical'))
os.environ.setdefault('SV_WMAX', '7')
import mzv
import seq
import sv


# Slots match the original fiveloop/tables edge lists.
DUALS = {
    66: ('V7_0', '30 01 23 12 40 34 41 24 15 52 45', (4,2), (3,0,1,5)),
    68: ('V7_2', '30 01 23 12 40 34 41 25 53 15 54', (1,3), (0,4,5,2)),
}


def check(condition, context):
    if not condition:
        raise ArithmeticError(context)


def tree(edges, selected, size):
    parts = list(range(size))
    for j in selected:
        a, b = (parts[k] for k in edges[j])
        if a == b:
            return False
        parts = [a if value == b else value for value in parts]
    return len(set(parts)) == 1


def dual_trees(edges, dual):
    check(len(edges) == len(dual) == 11, 'edge count')
    selected = 0
    trees = 0
    for subset in combinations(range(11), 6):
        good = tree(edges, subset, 7)
        check(good == tree(dual, set(range(11)) - set(subset), 6), subset)
        selected += 1
        trees += good
    check(trees > 0, 'no trees')
    return dict(subsets=selected, trees=trees)


def aligned(primal, historical):
    target = [tuple(sorted(e)) for e in historical]
    for relabel in permutations(range(7)):
        mapped = [tuple(sorted((relabel[u], relabel[v]))) for u,v in primal]
        if sorted(mapped) == sorted(target):
            return [mapped.index(edge) for edge in target]
    raise ArithmeticError('No matching historical edge order.')


def word_ring():
    check(sv.WMAX >= 7, 'SV_WMAX')
    counts = {}
    for w in sv.all_words(7):
        for dictionary in (sv.trans_inv(w), sv.trans_1mz(w), sv.tensor(w),
                           sv.swap_word(w), {'': sv.value_at_1(w)}):
            for residual, coefficients in dictionary.items():
                degree = sum(map(len,residual)) if isinstance(residual,tuple) else len(residual)
                for m,c in coefficients.items():
                    check(c and degree + sum(mzv.IWEIGHT[x] for x in m) == len(w), (w,m))
                    key = '*'.join(m) or '1'
                    counts[key] = counts.get(key,0)+1
    check(set(counts) == {'1','z3','z5','z3*z3','z7'}, counts)
    return dict(words=len(sv.all_words(7)), coefficients=dict(sorted(counts.items())))


def level_three(table, dual, hubs, path):
    q = 3
    results = []
    for alpha, expected in table['values']:
        # The dual position-space exponents are the primal Schwinger exponents.
        weights = seq.merge([(*e,a) for e,a in zip(dual,alpha)])
        plan = seq.plan(weights, q, *hubs, path)
        check(plan is not None, alpha)
        prefactor = Fraction(prod(factorial(a-1) for a in alpha), factorial(q-1))
        got = {'*'.join(m) or '1':str(c*prefactor) for m,c in seq.run(plan).items() if c}
        check(got == expected, (alpha,got,expected))
        results.append([alpha,got])
    digest = sha256(json.dumps(results, sort_keys=True, separators=(',',':')).encode()).hexdigest()
    return dict(orbits=len(results), values_sha256=digest)


def run():
    report = {'word_ring': word_ring()}
    original = json.loads((HERE/'original_v7.json').read_text())
    for index,(core,labels,hubs,path) in DUALS.items():
        dual = [tuple(map(int,s)) for s in labels.split()]
        remain = {tuple(sorted(e)) for e in dual if set(e).isdisjoint(hubs)}
        check(remain == {tuple(sorted(e)) for e in zip(path,path[1:])}, core)
        if index == 66:
            check(set(map(frozenset,dual)) ==
                  set(map(frozenset, [(1,0),(0,3),(3,2),(4,0),(4,3),
                                      (4,5),(1,5),(2,5),(1,2),(4,1),(4,2)])), core)
        table = json.loads((HERE.parent/'fiveloop'/'tables'/f'{core}_q3.json').read_text())
        check(table['core'] == core and int(table['q']) == 3, core)
        ordered = original[str(index)]['core_edges']
        slots = aligned(table['edges'],ordered)
        stats = dual_trees(table['edges'], dual)
        check(stats == dual_trees(ordered,[dual[i] for i in slots]), core)
        values = level_three(table,dual,hubs,path)
        previous = json.loads((HERE/f'control{index}.json').read_text())
        check(dict(index=index,core=core,**values) == previous, index)
        report[core] = dict(historical_slots=slots, **stats, **values)
    return report


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
