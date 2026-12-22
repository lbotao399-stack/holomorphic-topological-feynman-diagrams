"""Odd generators detect the two-column spectrum at weight (6,5)."""

from collections import Counter
from itertools import product, combinations_with_replacement
from functools import cache


@cache
def ex(w):
    if len(w) == 1:
        return {w: 1}
    a = Counter()
    for s, i in ex(w[1:]).items():
        a[w[:1] + s] += i
        a[s + w[:1]] += (-1 if len(w) % 2 else 1) * i
    return {k: v for k, v in a.items() if v}


def pivot(row, table):
    row = {k: v % 1009 for k, v in row.items() if v % 1009}
    while row:
        k = min(row)
        v = row[k]
        if k not in table:
            table[k] = {j: c * pow(v, -1, 1009) % 1009 for j, c in row.items()}
            return True
        for j, c in table[k].items():
            n = (row.get(j, 0) - v * c) % 1009
            if n:
                row[j] = n
            else:
                row.pop(j, None)
    return False


def base(degree):
    piv = {}
    for w in product(range(2), repeat=degree):
        if pivot(ex(w), piv):
            yield w


def perm_sign(a):
    s = 1
    for j, p in enumerate(a):
        if len(p) % 2:
            for q in a[j + 1 :]:
                if len(q) % 2 and q <= p:
                    if q == p:
                        return 0
                    s = -s
    return s


def test():
    piv = {}
    words = sum([list(base(d)) for d in range(2, 5)], [])
    t = 0
    for v in combinations_with_replacement(words, 4):
        if sum(map(len, v)) != 10 or not perm_sign(v):
            continue
        z = 5 - sum(map(sum, v))
        if z not in [0, 1]:
            continue
        t += 1
        col = Counter()
        for k in range(4):
            w = v[:k] + ((z,) + v[k],) + v[k + 1 :]
            sign = (-1) ** sum(map(len, v[:k]))
            for m in product(*(ex(a).items() for a in w)):
                seq = [x for x, c in m]
                coef = perm_sign(seq) * sign
                for _, c in m:
                    coef *= c
                col[tuple(sorted(seq))] += coef
        pivot(col, piv)
    return t, len(piv)
