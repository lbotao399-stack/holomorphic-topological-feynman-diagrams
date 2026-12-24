"""Direct Chevalley–Eilenberg tests at the edge of the five-vector range."""

import runpy
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations

from flint import fmpz_mat, nmod_mat


def sign(v):
    return (-1) ** sum(a > b for i, a in enumerate(v) for b in v[i + 1 :])


@cache
def normal(u, p):
    if u or not p or p[0]:
        return (((u, *p), 1),)
    return tuple(((i, *sorted(p[1:] + (i,))), -1) for i in range(1, 5))


def add(Z, t, c):
    if len(set(t)) < len(t):
        return
    s = tuple(sorted(t))
    Z[s] += sign(t) * c
    if Z[s] == 0:
        del Z[s]


def root(A, i, j):
    B = Counter()
    for z, c in A.items():
        for k, y in enumerate(z):
            for a in range(len(y)):
                if y[a] != (j if a else i):
                    continue
                w = y[:a] + ((i if a else j),) + y[a + 1 :]
                for t, r in normal(w[0], tuple(sorted(w[1:]))):
                    add(B, z[:k] + (t,) + z[k + 1 :], c * r * (1 if a else -1))
    return B


@cache
def split(y):
    v = y[0]
    p = y[1:]
    B = Counter()
    for i in range(2, len(p)):
        for a in combinations(range(len(p)), i):
            q = tuple(p[j] for j in a)
            r = tuple(x for j, x in enumerate(p) if j not in a)
            for s in range(5):
                for u, g in normal(s, q):
                    for h, t in normal(v, tuple(sorted(r + (s,)))):
                        add(B, (u, h), g * t)
    return B


def ce(A):
    B = Counter()
    for z, c in A.items():
        for j, y in enumerate(z):
            for u, t in split(y).items():
                add(B, z[:j] + u + z[j + 1 :], (-1) ** j * t * c)
    return B


def rank(A, prime=None):
    if not A:
        return 0
    keys = sorted(set().union(*A))
    rows = [[b[x] for x in keys] for b in A]
    return (nmod_mat(rows, prime) if prime else fmpz_mat(rows)).rank()


def cup():
    a = Counter({((1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0), (4, 0, 0, 0)): 1})
    assert not ce(a)
    assert all(not root(a, i, i + 1) for i in range(4))
    B = Counter()
    for j, t in enumerate((132, -22, 1)):
        for z, c in a.items():
            add(B, z + ((4,) + (0,) * j + (1,) * (2 - j),), t * c)
        a = root(a, 1, 0)
    assert all(not root(B, i, i + 1) for i in range(4))
    assert not ce(B)
    return B


def vectors(k, total=12):
    vec = []
    for orders in combinations_with_replacement(range(2, total - 7), 5):
        if sum(orders) != total:
            continue
        for slots in combinations(range(5), k):
            for a in range(4 if k == 3 else 1):
                z = Counter()
                for b in permutations(range(5 - k, 5)):
                    u = [4] * 5
                    for i, j in zip(slots, b):
                        u[i] = j
                    for y in [a, 4] if k == 3 else [-1]:
                        x = tuple(
                            (u[i],) + (0,) * (m - (i == y)) + (1,) * (i == y)
                            for i, m in enumerate(orders)
                        )
                        add(z, x, sign(b) * (-1) ** (y == 4))
                if z and rank(vec + [z]) > len(vec):
                    vec.append(z)
    return vec


def direct(paths):
    from algebra import P

    pr = runpy.run_path(str(paths / "four-spin" / "passive.py"))["pr"]

    def sizes(w):
        return [pr.size(w, pr.shifts(j), j) for j in range(1, 7)]

    assert sizes((11, -1, -1, -1, -2)) == [0, 0, 0, 0, 1, 0]
    for k, total, w, d in [
        (4, 12, (12, -1, -1, -1, -2), 2),
        (4, 13, (13, -1, -1, -1, -2), 4),
        (3, 12, (11, 1, -1, -1, -3), 3),
    ]:
        V = vectors(k, total)
        assert all(not root(z, i, i + 1) for z in V for i in range(4))
        D = [ce(z) for z in V]
        assert all(not ce(z) for z in D)
        assert len(V) == sizes(w)[4] == rank(D) == d
        print("direct", *w, len(V), rank(D))
        if k == 3:
            B = cup()
            assert rank(D + [B]) == rank(D + [B], P) == 4
            print("cup", len(B), rank(D + [B]))
