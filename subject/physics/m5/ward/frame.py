"""Four-wave coefficient tensors independent of invariant contractions."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd

import flint

KIND = "XAO"
WEIGHT = ([0] * 3, [2, 0, -2], [1, -1] * 3)
RAISE = ({}, {1: (0, -2), 2: (1, 1)}, {j: (j - 1, 1) for j in (1, 3, 5)})


def sectors(n):
    for o in range(0, n + 1, 2):
        for x in range(n - o + 1):
            yield x, n - o - x, o


@cache
def tags(sec):
    x, a, o = sec
    return (0,) * x + (1,) * a + (2,) * o


@cache
def words(sec, weight=0):
    shape = tags(sec)
    return [
        w
        for w in product(*(range(len(WEIGHT[i])) for i in shape))
        if sum(WEIGHT[i][j] for i, j in zip(shape, w)) == weight
    ]


def elementary(i, j):
    """Change frame for interchanging p_i and p_(i+1)."""
    if i < 2:
        k = i if j == i + 1 else i + 1 if j == i else j
        return [(k, 1)]
    if j == 2:
        return [(2, -1)]
    return [(j, 1), (2, -1)]


def exchange(slot, k, j):
    if k == 0:
        return elementary(slot, j)
    if k == 1:
        return [(j, 1)]
    pos, s = divmod(j, 2)
    return [
        (2 * t + s, c) for t in range(3) for i, c in elementary(slot, t) if i == pos
    ]


def constraints(sec):
    x, _a, o = sec
    shape = tags(sec)
    for w in words(sec, -2):
        row = Counter()
        for i, (k, j) in enumerate(zip(shape, w)):
            if j in RAISE[k]:
                v, s = RAISE[k][j]
                row[w[:i] + (v,) + w[i + 1 :]] += s
        if row:
            yield row
    if o == 4:
        sets = {}
        for w in words(sec):
            fixed = tuple(sorted(i // 2 for i in w)), tuple(i % 2 for i in w)
            sets.setdefault(fixed, Counter())[w] = 1
        yield from sets.values()
    for w in words(sec):
        for i in range(3):
            if shape[i] != shape[i + 1]:
                continue
            y = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
            sign = (-1) ** (1 + o // 2) * (1 if shape[i] == 2 else -1)
            row = Counter({w: 1})
            for z in product(*(exchange(i, k, j) for k, j in zip(shape, y))):
                c = sign
                for _, f in z:
                    c *= f
                row[tuple(v for v, _ in z)] -= c
            yield row
        if o == 2 and x and 0 not in w[:x] and max(w[-2:]) < 2:
            yield Counter({w: 1})


@cache
def basis(sec):
    ww = words(sec)
    if not ww:
        return []
    rows = list(constraints(sec))
    m = flint.fmpz_mat([[r[w] for w in ww] for r in rows])
    b, n = m.nullspace()
    mat = b.tolist()
    assert not any((m * b).entries()) and m.rank() + n == len(ww)
    assert flint.fmpz_mat([row[:n] for row in mat]).rank() == n
    data = []
    for i in range(n):
        column = [int(row[i]) for row in mat]
        d = gcd(*column)
        data.append({w: c // d for w, c in zip(ww, column) if c})
    return data


if __name__ == "__main__":
    assert [len(basis(s)) for s in sectors(4)] == [1, 0, 4, 0, 6, 6, 14, 19, 7]
    print(
        "Spin, polynomiality and adjacent exchanges at the independent 3-momentum frame"
    )
    for s in sectors(4):
        print(s, "projection from", len(words(s)), "to", len(basis(s)))
