"""Oriented simple triangulations of a labelled triangle."""

from itertools import combinations
from functools import cache
from collections import Counter
from flint import fmpz_mat


def norm(x):
    i = x.index(min(x))
    return x[i:] + x[:i]


def key(T):
    return tuple(sorted(norm(t) for t in T))


def chord(e):
    return tuple(sorted(e))


def edges(t):
    return tuple(zip(t, t[1:] + t[:1]))


def diags(T):
    E = Counter(chord(e) for t in T for e in edges(t))
    return sorted(e for e, n in E.items() if n == 2)


def star(T, t, x):
    return key([a for a in T if a != t] + [(i, j, x) for i, j in edges(t)])


def flips(T):
    M = {e: sum(t) - sum(e) for t in T for e in edges(t)}
    for a, b in diags(T):
        c, d = M[a, b], M[b, a]
        if (c, d) in M or (d, c) in M:
            continue
        U = [t for t in T if not {a, b} <= set(t)]
        yield key(U + [(c, a, d), (c, d, b)])


def tri(n):
    T = ((0, 1, 2),)
    for i in range(n):
        T = star(T, T[0], i + 3)

    @cache
    def canon(X):
        m = {0: 0, 1: 1, 2: 2}
        # ordered breadth first
        M = {e: sum(a) - sum(e) for a in X for e in edges(a)}
        Q = [(0, 1)]
        seen = set()
        while Q:
            i, j = Q.pop(0)
            z = M.get((i, j))
            if z is None or (i, j) in seen:
                continue
            if z not in m:
                m[z] = len(m)
            Q.extend([(i, z), (z, j)])
            seen.add((i, j))
        assert len(m) == n + 3
        return key(tuple(tuple(m[i] for i in t) for t in X))

    Q = [canon(T)]
    S = set(Q)
    for t in Q:
        for u in flips(t):
            q = canon(u)
            if q not in S:
                Q.append(q)
                S.add(q)
    assert len(Q) == count(3, n)
    return Q


def sign(v):
    return (-1) ** sum(x > y for x, y in combinations(v, 2))


def orientation(T):
    e = diags(T)
    slots = []
    K = []
    for a, b in edges((0, 1, 2)):
        slots.append((a, b))
    for a, b in e:
        slots.extend(((a, b), (b, a)))
    ordmap = {v: i for i, v in enumerate(slots)}
    s = sign([ordmap[e] for t in T for e in edges(t)])
    for t in T[:-1]:
        K.append([int((i, j) in edges(t)) - int((j, i) in edges(t)) for i, j in e])
    for k in range(3, 3 + (len(T) - 1) // 2):
        K.append([int(i == k) - int(j == k) for i, j in e])
    q = fmpz_mat(K).det()
    return s * (1 if q > 0 else -1)


@cache
def count(p, n):
    if p == 2:
        return int(n == 0)
    n0 = sum(count(k, d) * count(p + 1 - k, n - d) for k in range(2, p) for d in range(n + 1))
    if not n:
        return n0
    return n0 + count(p + 1, n - 1) - sum(count(3, d) * count(p, n - 1 - d) for d in range(n))
