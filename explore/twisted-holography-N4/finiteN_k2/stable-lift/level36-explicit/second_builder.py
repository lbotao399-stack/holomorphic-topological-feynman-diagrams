"""Reconstruct both local levels and check the full second-column records.

Each signed four-path sum is a closed chain for the y-raising action.
The remaining coefficients use only the two- and three-path endpoint maps.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import accumulate, combinations, permutations

from second_column import HERE, literal_trace_zero, inventory, read, source, ow
from descent import order_sign
from polarized import add, alternating, cycles, delta, extend


def embed(traces, paths, perm, marks):
    letters = sum(traces + paths, ())
    tags = ['x'] * len(letters)
    pairing = []
    for word in traces + paths:
        start = len(pairing)
        pairing.extend((*range(start+1, start+len(word)), start))
    ends = list(accumulate(map(len, traces + paths)))[len(traces):]
    for i, end in enumerate(ends):
        tags[end-1] = marks[i]
        pairing[end-1] = ends[perm[i]] - len(paths[perm[i]])
    return ow.diagram_words((letters, tuple(pairing), ''.join(tags)))


@cache
def alternating_four(pair, dual):
    out = {}
    for (perm, _), sign in alternating('xxxx').items():
        i, j = (perm.index(a) for a in pair) if dual else pair
        marks = ''.join('h' if a in (i, j) else 'y' for a in range(4))
        add(out, (perm, marks), sign * (-1)**(i > j))
    assert len(out) == 24
    assert all(m.count('y') == 2 for p, m in delta(out, 3, 2))
    return out


def cut(words):
    """Cut the trace cycles at all non-x edges, including the cyclic wrap."""
    sign, (letters, perm, marks) = ow.words_diagram(words)
    closed, paths = [], []
    for loop in cycles(perm):
        cuts = [i for i, t in enumerate(loop) if marks[t] != 'x']
        if not cuts:
            closed.append(loop)
            continue
        start = 0
        for i in cuts:
            paths.append(loop[start:i+1])
            start = i+1
        paths[-len(cuts)] = loop[start:] + paths[-len(cuts)]

    def translate(indices):
        return tuple(letters[i] for i in indices)

    paths.sort(key=translate)
    sign *= order_sign(sum(closed + paths, ()), letters, marks)
    starts = [path[0] for path in paths]
    sigma = tuple(starts.index(perm[path[-1]]) for path in paths)
    tags = ''.join(marks[path[-1]] for path in paths)
    return sign, (tuple(map(translate, closed)), tuple(map(translate, paths))), (sigma, tags)


@cache
def local_basis(n):
    """Pivot only on the y-raising terms. Keep their complete preimages."""
    basis = {}
    for perm in permutations(range(n)):
        for pair in combinations(range(n), 2):
            marks = ''.join('h' if a in pair else 'y' for a in range(n))
            preimage = {(perm, marks): Fraction(1)}
            row = {a: v for a, v in delta(preimage, 3, 2).items() if 'x' not in a[1]}
            while row:
                pivot = max(row)
                weight = row[pivot]
                if pivot not in basis:
                    basis[pivot] = ({a: v / weight for a, v in row.items()},
                                    {a: v / weight for a, v in preimage.items()})
                    break
                other, witness = basis[pivot]
                extend(row, other, -weight)
                extend(preimage, witness, -weight)
    return basis


def lower(residual, n):
    groups = defaultdict(dict)
    for words, c in residual.items():
        if sum(w.count(100) for w in words) != n-1:
            continue
        sign, key, diagram = cut(words)
        add(groups[key], diagram, sign * c)
    out = {}
    basis = local_basis(n)
    for (traces, paths), group in groups.items():
        stabilizer = [q for q in permutations(range(n)) if tuple(paths[i] for i in q) == paths]
        row = {}
        for q in stabilizer:
            sign = (-1)**sum(ow.ALG.pword(paths[i]) * ow.ALG.pword(paths[j])
                             for a, i in enumerate(q) for j in q[a+1:] if i > j)
            for (perm, marks), c in group.items():
                # The incoming group has one h, so h reordering gives +1.
                key = tuple(q.index(perm[i]) for i in q), ''.join(marks[i] for i in q)
                add(row, key, sign * c / len(stabilizer))
        preimage = {}
        while row:
            pivot = max(row)
            weight = row[pivot]
            other, witness = basis[pivot]
            extend(row, other, -weight)
            extend(preimage, witness, weight)
        for (perm, marks), c in preimage.items():
            sign, key = embed(traces, paths, perm, marks)
            if sign:
                add(out, key, c * sign)
    return out


def subtract(residual, step):
    for key, c in ow.endpoint(step).items():
        if not literal_trace_zero(key):
            add(residual, key, -c)


def rebuild(record):
    block = record['block']
    letters = next(k for k, (i, _) in inventory().items() if i == block)
    residual = source({letters})[0][letters]
    print('block', block, 'target', len(residual), flush=True)
    solution = {}
    for traces, paths, pair, dual, weight in record['alternating']:
        t, p = tuple(map(tuple, traces)), tuple(map(tuple, paths))
        for (perm, marks), c in alternating_four(tuple(pair), dual).items():
            sign, key = embed(t, p, perm, marks)
            if sign:
                add(solution, key, Fraction(weight) * c * sign)
    subtract(residual, solution)
    print('two inverses', len(solution), 'remaining terms', len(residual), flush=True)
    for n in (3, 2):
        step = lower(residual, n)
        extend(solution, step)
        subtract(residual, step)
        print('inverse degree', n-2, len(step), 'remaining terms', len(residual), flush=True)
    assert not residual
    expected = {tuple(map(tuple, k)): Fraction(v) for k, v in record['second_column']}
    assert solution == expected
    print('verified', len(expected), 'coefficients', flush=True)


if __name__ == '__main__':
    for path in sorted(HERE.glob('second-column-*.json.gz')):
        rebuild(read(path))
