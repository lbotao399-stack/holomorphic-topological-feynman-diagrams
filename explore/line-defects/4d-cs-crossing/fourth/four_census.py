"""All fourth-order ordered trivalent crossings after the exterior zeros."""
import json
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
from four_colors import N, color


def canonical(v, d, edges, x, y):
    """Vertices 0,...,v-1 and d auxiliary symbols for the direct edges."""
    forms = []
    for m, n in product(permutations(range(v)), permutations(range(v, v+d))):
        p = m+n
        forms.append((tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in edges)),
                      tuple(p[i] for i in x), tuple(p[i] for i in y)))
    assert forms.count(min(forms)) == 1  # ordinary ordered symmetry factor is one
    return v, d, min(forms)


def raw():
    """Enumerate simple bulk graphs and all endpoint orders."""
    counts, classes = Counter(), set()
    for v in range(9):
        vertices = range(v)
        possible = list(combinations(vertices, 2))
        for d in range((8-v)//2+1):
            b = 2*v+d-4
            if not 0 <= b <= len(possible) or (v >= 2 and 2*b >= 3*(v-1)):
                continue
            for edges in combinations(possible, b):
                slots = [3-sum(i in e for e in edges) for i in vertices]
                if any(not 0 <= n <= 2 for n in slots):
                    continue
                # The degree and common Euler kernel apply to every induced graph.
                if any(2*sum(set(e) <= set(S) for e in edges) >= 3*(k-1)
                       for k in range(v, 1, -1) for S in combinations(vertices, k)):
                    continue
                for pair in product(*[([()] if n == 0 else [(0,), (1,)] if n == 1
                                        else [(0, 1)]) for n in slots]):
                    units = [tuple(i for i, ends in enumerate(pair) if j in ends)
                             for j in range(2)]
                    if v == b == 4 and len(units[0]) != 2:
                        continue
                    lines = [u+tuple(range(v, v+d)) for u in units]
                    if not all(lines):
                        continue
                    for x, y in product(*(permutations(line) for line in lines)):
                        counts[v] += 1
                        classes.add(canonical(v, d, edges, x, y))
    assert counts == {0: 576, 2: 36, 3: 72, 4: 72}
    return counts, classes


RING = tuple((i, (i-1) % 4+4, i+4) for i in range(4))
RING_PAIRS = (((0, 1), (2, 3)), ((0, 1), (3, 2)), ((0, 2), (1, 3)))


def ordered():
    for order in permutations(range(4)):
        yield 'exchange', tuple(range(4)), order, ()
    for x, y in product(permutations((0, 1, 5)), permutations((2, 3, 5))):
        if x.index(0) < x.index(1):
            yield 'paired', x, y, ((0, 2, 4), (1, 3, 4))
    for x, y in product(permutations((0, 1, 2)), permutations((3, 4))):
        if x.index(0) < x.index(2):
            vertices = ((0, 3, 5), (1, 5, 6), (2, 4, 6))
            yield 'path-A', x, y, vertices
            yield 'path-B', y, x, vertices
    for name, (x, y) in zip(('adjacent', 'adjacent-reversed', 'alternating'), RING_PAIRS):
        yield name, x, y, RING


def identify(x, y, vertices):
    v = len(vertices)
    indices = set().union(*vertices)
    ends = {e: tuple(i for i, u in enumerate(vertices) if e in u) for e in indices}
    shared = set(x) & set(y)
    assert not shared & indices
    edges = tuple(pair for pair in ends.values() if len(pair) == 2)
    symbols = {
        e: vs[0] for e, vs in ends.items() if len(vs) == 1}
    symbols.update({e: v+i for i, e in enumerate(sorted(shared))})
    def map_line(line):
        return tuple(symbols[i] for i in line)
    return canonical(v, len(shared), edges, map_line(x), map_line(y))


def direct(rank, x, y, vertices):
    """Independent integer contraction on all matrix units, with direct-edge scales."""
    T = np.eye(rank**2, dtype=np.int64).reshape(rank**2, rank, rank)
    dual = T.swapaxes(1, 2)
    scaled = rank*dual-np.einsum('aii,jk->ajk', T, np.eye(rank, dtype=np.int64))
    shared = set(x) & set(y)
    seen = set()
    args, offset = [], 10
    for line in (x, y):
        for i, e in enumerate(line):
            args.extend([scaled if e in seen else T, [e, offset+i, offset+i+1]])
            seen.add(e)
        offset += 6
    for ordered in vertices:
        matrices = []
        for e in ordered:
            matrices.append(dual if e in seen else T)
            seen.add(e)
        a, b, c = matrices
        t = (np.einsum('aij,bjk,cki->abc', a, b, c)
             - np.einsum('bij,ajk,cki->abc', b, a, c))
        args.extend([t, list(ordered)])
    return (np.einsum(*args, [10, 10+len(x), 16, 16+len(y)], optimize='greedy'),
            rank**len(shared))


def main():
    counts, classes = raw()
    seen, rows = set(), []
    for name, x, y, vertices in ordered():
        key = identify(x, y, vertices)
        assert key not in seen
        seen.add(key)
        P, I = color(x, y, vertices)
        for n in (2, 3, 4):
            value, scale = direct(n, x, y, vertices)
            eye = np.eye(n, dtype=np.int64)
            swap = np.einsum('il,jk->ijkl', eye, eye)
            identity = np.einsum('ij,kl->ijkl', eye, eye)
            p, i = (int(scale*f.subs(N, n)) for f in (P, I))
            assert np.array_equal(value, p*swap+i*identity)
        rows.append(dict(shape=name, first=x, second=y, vertices=vertices, P=str(P), I=str(I)))
    assert seen == classes and len(rows) == 57
    assert color((0, 1), (2, 3), ((0, 2, 4), (1, 3, 4))) == (2, -2*N)
    assert color((0, 1), (3, 2), ((0, 2, 4), (1, 3, 4))) == (2-N**2, -N)
    totals = Counter(row['shape'] for row in rows)
    result = dict(raw_counts=counts, ordered_counts=totals,
                  full_integer_tensor_replays=3*len(rows), rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=1)+'\n')
    print(dict(totals), 'ranks 2, 3, 4 pass every matrix entry')


if __name__ == '__main__':
    main()
