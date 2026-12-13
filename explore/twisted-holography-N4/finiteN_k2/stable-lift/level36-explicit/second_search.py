"""Find four-path alternating witnesses with exact sparse elimination.

The search is a heuristic. The builder and endpoint replay check its outputs
in the full algebra without relying on completeness of this search.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache, lru_cache

from second_builder import HERE, alternating_four, cut, inventory, ow, read, source
from polarized import add, cycles, delta, extend


@lru_cache(131072)
def sorted_words(traces, paths):
    sign = 1
    for pieces in (traces, paths):
        odd = [x for x in pieces if ow.ALG.pword(x)]
        if len(odd) != len(set(odd)):
            return 0, None
        sign *= (-1)**sum(a > b for i, a in enumerate(odd) for b in odd[i+1:])
    return sign, (tuple(sorted(traces)), tuple(sorted(paths)))


def alternating_target(residual):
    result = {}
    for words, value in residual.items():
        if sum(w.count(100) for w in words) != 2:
            continue
        sign, (traces, paths), (perm, _) = cut(words)
        factor, key = sorted_words(traces, paths)
        if factor:
            add(result, key, value * sign * factor * (-1)**(3-len(cycles(perm))))
    return result


@cache
def pattern(pair, dual):
    """Compute the concatenation and closure weights on four abstract paths."""
    out = {}
    for (perm, marks), c in delta(alternating_four(pair, dual), 3, 2).items():
        i = marks.index('x')
        assert marks.count('x') == 1
        j = perm[i]
        closed = ((i,),) if i == j else ()
        opened = [(v,) for v in range(4) if v not in (i, j)]
        if i != j:
            opened.append((i, j))
        sign = (-1)**(3-len(cycles(perm))+len(closed))
        add(out, (closed, tuple(sorted(opened))), c * sign)
    return out


def relation(traces, paths, pair, dual):
    parity = [ow.ALG.pword(w) for w in paths]
    row = {}
    for (closed, opened), weight in pattern(pair, dual).items():
        new_traces, sign = traces, 1
        if closed:
            word = paths[closed[0][0]]
            if len(word) == 1:
                continue
            sign, word = ow.ALG.canon_cyclic(word)
            if not sign:
                continue
            new_traces = traces + (word,)
        order = sum(closed + opened, ())
        sign *= (-1)**sum(parity[i]*parity[j] for a, i in enumerate(order)
                          for j in order[a+1:] if i > j)
        new_paths = tuple(sum((paths[i] for i in indices), ()) for indices in opened)
        factor, key = sorted_words(new_traces, new_paths)
        if factor:
            add(row, key, weight * sign * factor)
    return row


def parents(key):
    traces, paths = key
    for i, w in enumerate(paths):
        for j in range(1, len(w)):
            yield traces, tuple(sorted(paths[:i] + paths[i+1:] + (w[:j], w[j:])))
    for i, w in enumerate(traces):
        for j in range(len(w)):
            yield traces[:i] + traces[i+1:], tuple(sorted(paths + (w[j:] + w[:j],)))


def solve(target, max_rows):
    target = dict(target)
    basis, seen, witness, operations = {}, set(), {}, []
    shared = set.intersection(*(set(t) for t, p in target))
    degree = Counter(q for k in target for q in set(parents(k)) if shared.issubset(q[0]))
    priority = {k: (0, k) for k in target}

    def pivot(row):
        return max(row, key=priority.__getitem__)

    def reduce(row, uses):
        while row:
            a = pivot(row)
            if a not in basis:
                return
            other, index = basis[a]
            add(uses, index, row[a])
            extend(row, other, -row[a])

    while degree:
        todo = sorted(degree, key=lambda q: (-degree[q], -len(q[0]), q))
        frontier = set()
        for t, p in todo:
            seen.add((t, p))
            for dual in range(2):
                for i in range(1, 4):
                    arg = t, p, (0, i), dual
                    row = relation(*arg)
                    for k in row:
                        if k not in priority:
                            frontier.add(k)
                            priority[k] = (len(priority), k)
                    uses = {}
                    reduce(row, uses)
                    if row:
                        if len(basis) >= max_rows:
                            raise RuntimeError('elimination budget exhausted before finding a witness')
                        a = pivot(row)
                        c = Fraction(1, row[a])
                        basis[a] = ({x: v*c for x, v in row.items()}, len(operations))
                        operations.append((arg, c, uses))
            reduce(target, witness)
            if not target:
                result = {}
                for j in reversed(range(len(operations))):
                    if j in witness:
                        arg, c, uses = operations[j]
                        add(result, arg, c * witness[j])
                        extend(witness, uses, -c * witness[j])
                return result, len(seen), len(basis)
        degree = Counter(q for k in frontier for q in set(parents(k))
                         if q not in seen and shared.issubset(q[0]))
    raise ArithmeticError('no witness with this choice of spectator traces')


def replay(path, max_rows):
    record = read(path)
    letters = next(k for k, (i, _) in inventory().items() if i == record['block'])
    target = alternating_target(source({letters})[0][letters])
    solution, visited, pivots = solve(target, max_rows)
    expected = {(tuple(map(tuple, t)), tuple(map(tuple, p)), tuple(pair), dual): Fraction(c)
                for t, p, pair, dual, c in record['alternating']}
    assert solution == expected
    for arg, c in solution.items():
        extend(target, relation(*arg), -c)
    assert not target
    print('block', record['block'], 'parents', visited, 'pivots', pivots,
          'nonzero witnesses', len(solution), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-rows', type=int, default=13000)
    args = parser.parse_args()
    for path in sorted(HERE.glob('second-column-*.json.gz')):
        replay(path, args.max_rows)
