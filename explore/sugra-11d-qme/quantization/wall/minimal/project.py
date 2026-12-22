"""A highest two-H test on the (11,5,2) tetrahedron into (9,5,2)."""

import os
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import factorial
from pathlib import Path

wall = Path(os.environ.get("WALL_ROOT", Path(__file__).resolve().parents[1])).resolve()
sys.path.insert(0, str(wall))
from tetra18.verify import P, T, det, mul, reflection


def raising(i, j, k, a, b, c, r):
    x, y, z = 11 - i, 5 - j, 2 - k
    if r == 1:
        if a:
            yield (i, j, k, a - 1, b, c), a * (x - y - b + c - a + 1)
        if b:
            yield (i, j, k, a, b - 1, c + 1), -b
        if i:
            yield (i - 1, j + 1, k, a, b, c), -j - 1
    else:
        if b:
            yield (i, j, k, a + 1, b - 1, c), b
        if c:
            yield (i, j, k, a, b, c - 1), c * (y - z - c + 1)
        if j:
            yield (i, j - 1, k + 1, a, b, c), -k - 1


table = {
    (0, 0, 2, 0, 2, 0): 84,
    (0, 0, 2, 1, 1, 1): 14,
    (0, 0, 2, 2, 0, 2): 4,
    (0, 1, 1, 1, 1, 0): 77,
    (0, 1, 1, 2, 0, 1): 22,
    (0, 2, 0, 2, 0, 0): 220,
    (1, 0, 1, 0, 1, 0): 462,
    (1, 0, 1, 1, 0, 1): 77,
    (1, 1, 0, 1, 0, 0): 770,
    (2, 0, 0, 0, 0, 0): 4620,
}


def highest():
    for r in (1, 2):
        total = Counter()
        for term, m in table.items():
            i, j, k, a, b, c = term
            assert i + j + k == 2 and i + a + b == 2 and j + c == a and k == b + c
            coef = Fraction(m, factorial(a) * factorial(b) * factorial(c))
            for u, z in raising(*term, r):
                total[u] += z * coef
        assert not any(total.values())
    print("Two H entries, weight (9,5,2), both raising operators zero")


weights = list(table)
allow = set()
for w in weights:
    allow.update(product(*(range(e + 1) for e in w)))
pad = (0,) * 6


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def basis(i):
    return tuple(int(i == j) for j in range(6))


X = {0: pad, 1: basis(3), 2: basis(4), 3: basis(0)}
Y = {1: pad, 2: basis(5), 3: basis(1)}
Z = {2: pad, 3: basis(2)}


def minor(*args):
    out = Counter()
    for choice in product(*(m.items() for m in args)):
        order, sign = zip(*choice)
        if len(set(order)) < len(order):
            continue
        m = tuple(sum(g) for g in zip(*sign))
        idx = (tuple(sorted(order)),)
        out[m, idx] += (-1) ** sum(x > y for x, y in combinations(order, 2))
    return out


def one(col):
    return Counter({(w, ((x, col),)): 1 for x, w in X.items()})


def expand():
    t = {(pad, ()): 1}
    for p in [minor(X, Y, Z)] * 2 + [minor(X, Y)] * 3 + [one(1)] + [one(2)] * 5:
        nxt = Counter()
        for (w, h), v in t.items():
            for (z, g), u in p.items():
                j = add(w, z)
                if j in allow:
                    nxt[j, tuple(sorted(h + ((len(h) >= 5, g[0]),)))] += u * v
        t = nxt
    out = Counter()
    for (w, h), v in t.items():
        if w in table:
            out[h] += v * table[w]
    return {h: v for h, v in out.items() if v}


def check(terms, A):
    x = [v[T] for v in A]

    @cache
    def value(isleaf, idx):
        if isleaf:
            return x[idx[0]][:, idx[1]]
        if len(idx) == 3:
            return det(*(x[z] for z in idx))
        a, b = (x[z] for z in idx)
        return (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) % P

    out = 0
    for word, m in terms.items():
        out += int(mul(m, *(value(*k) for k in word)).sum())
    return out % P


if __name__ == "__main__":
    assert __debug__
    highest()
    terms = expand()
    assert len(terms) == 73
    assert len(T) == 362880
    x = check(terms, reflection(0))
    assert x == 240
    print("First tetrahedron", len(terms), "monomials, minor", x, "modulo", P)
