"""First bracket on the three-row 555 tensor, via a C6.C4.C4 projection."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import prod

from sympy import Matrix


def push(row, a, b):
    out = Counter()
    for key, m in row.items():
        for j, col in enumerate(key):
            if a not in col or b in col:
                continue
            d = tuple(sorted((set(col) - {a}) | {b}))
            w = list(key)
            w[j] = d
            out[tuple(sorted(w[:4])) + tuple(w[4:])] += m
    return {k: v for k, v in out.items() if v}


def columns(rows):
    keys = sorted({k for row in rows for k in row})
    if not keys:
        return Matrix.zeros(0, len(rows))
    return Matrix([[row.get(k, 0) for row in rows] for k in keys])


@cache
def basis(w):
    start = (5, 5, 4) + (0,) * (len(w) - 3)
    if w == start:
        return ({((0, 1, 2),) * 4 + ((0, 1),): 1},)
    if min(w) < 0 or any(sum(w[:i]) > sum(start[:i]) for i in range(1, len(w))):
        return ()
    rows = []
    for j in range(1, len(w)):
        if w[j]:
            v = list(w)
            v[j] -= 1
            v[j - 1] += 1
            rows.extend(push(row, j - 1, j) for row in basis(tuple(v)))
    return tuple(rows[i] for i in columns(rows).rref()[1])


def highest(w):
    rows = []
    for b, c in combinations(range(len(w)), 2):
        v = list(w)
        v[b] -= 1
        v[c] -= 1
        rows.extend(
            {key + ((b, c),): x for key, x in row.items()} for row in basis(tuple(v))
        )
    raised = [
        {(j, k): v for j in range(1, len(w)) for k, v in push(row, j, j - 1).items()}
        for row in rows
    ]
    vectors = columns(raised).nullspace()
    assert len(vectors) == 1
    out = Counter()
    for x, row in zip(vectors[0], rows):
        for key, m in row.items():
            out[key] += x * m
    return {k: v for k, v in out.items() if v}


def two(a, b, i, j):
    return a[i] * b[j] - a[j] * b[i]


def three(a, b, c, t):
    i, j, k = t
    return a[i] * two(b, c, j, k) + a[j] * two(b, c, k, i) + a[k] * two(b, c, i, j)


S = (3, 2, 7, 9, 8)
T = (4, -7, 2, 5, 3)
U = (1, 4, 8, -3, -5)
A = (3, 4, 1, 8, 3)
B = (1, 7, 3, 2, -2)
C = (1, 8, 7, 6, 12)
D = (1, 9, 0, 2, 3)


def test(key):
    pair, (b, c) = key[-2:]
    v = [three(T, C, D, (b, c, j)) for j in range(5)]
    return two(S, U, *pair) * sum(
        three(S, A, B, t[0])
        * three(S, v, U, t[1])
        * prod(three(S, T, U, a) for a in t[2:])
        for t in permutations(key[:4])
    )


if __name__ == "__main__":
    for shape in [(6, 6, 4), (6, 5, 4, 1), (5, 5, 4, 1, 1)]:
        h = highest(shape)
        val = sum(x * test(k) for k, x in h.items())
        assert val != 0
        print(shape, "terms", len(h), "test", val)
