"""Rational representatives on ordinary normal Taylor coefficients."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import gcd, lcm

assert __debug__
L = ((10, 0, -3), (10, 0, -2), (10, 2, -4), (11, 0, -3), (12, 0, -4))


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b))


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def e(i):
    return tuple(int(i == j) for j in range(3))


def wt(x):
    return sub(x[:3], e(x[-1]))


def basis(m):
    for a in range(m + 1):
        for b in range(m + 1 - a):
            p = (a, b, m - a - b)
            for i in range(3):
                if i == 2 and p[i] > 0:
                    continue
                x = (*p, i)
                yield x


@cache
def expansion(x):
    a = wt(x)
    u = x[-1]
    if min(a) < 0:
        return ((x, Q(1)),)
    return ((x, Q(1)), ((*add(a, e(2)), 2), -Q(a[u] + 1, a[2] + 1)))


@cache
def bracket(x, y):
    z = defaultdict(Q)
    for (p, v), (q, w) in product(expansion(x), expansion(y)):
        i, j = p[-1], q[-1]
        t = add(p[:3], q[:3])
        if q[i]:
            z[(*sub(t, e(i)), j)] += q[i] * v * w
        if p[j]:
            z[(*sub(t, e(j)), i)] -= p[j] * v * w
    return tuple((X, b) for X, b in z.items() if b and (X[3] != 2 or X[2] == 0))


@cache
def wedge(h, a):
    remain = sum(a) + h - a[0]
    if min(a) < -h:
        return ()
    if remain < 0:
        return ()
    fields = sorted(
        x for m in range(2, sum(a) - h + 3) for x in basis(m) if m - wt(x)[0] <= remain
    )
    weights = {x: wt(x) for x in fields}

    def rec(i, k, b):
        if k == 0:
            if b == (0, 0, 0):
                yield ()
            return
        for j in range(i, len(fields)):
            x = fields[j]
            z = sub(b, weights[x])
            if min(z) < 1 - k or sum(z) < k - 1 or z[0] > sum(z) + k - 1:
                continue
            for tail in rec(j + 1, k - 1, z):
                yield (x,) + tail

    return tuple(rec(0, h, a))


@cache
def space(h, a, r):
    if not r:
        return wedge(h, a)
    assert r == 1
    return tuple(
        v + (label,)
        for m in range(sum(a) - h + 2)
        for label in basis(m)
        for v in wedge(h, sub(a, wt(label)))
    )


def put(row, w, t, J, h):
    strict = w[:h]
    if len(set(strict)) < len(strict):
        return
    k = J[tuple(sorted(strict)) + w[h:]]
    sg = (-1) ** sum(a > b for a, b in combinations(strict, 2))
    row[k] = row.get(k, 0) + sg * t
    if not row[k]:
        del row[k]


def mat(h, a, r):
    J = {x: i for i, x in enumerate(space(h, a, r))}
    for v in space(h + 1, a, r):
        row = {}
        for i, j in combinations(range(h + 1 + r), 2):
            for x, c in bracket(v[i], v[j]):
                z = v[:i] + v[i + 1 : j] + v[j + 1 :]
                if j <= h:
                    put(row, (x,) + z, c * (-1) ** (i + j), J, h)
                else:
                    put(row, z + (x,), c * (-1) ** (i + j + h), J, h)
        yield row


def raising(h, a, i, r):
    J = {x: s for s, x in enumerate(space(h, a, r))}
    b = (*e(i + 1), i)
    for v in space(h, sub(a, wt(b)), r):
        row = {}
        for j in range(h + r):
            for x, c in bracket(b, v[j]):
                put(row, v[:j] + (x,) + v[j + 1 :], c, J, h)
        yield row


def addrow(x, y, t):
    for i, v in y.items():
        x[i] = x.get(i, 0) + v * t
        if not x[i]:
            del x[i]


def reduce(rows):
    B = {}
    for row in sorted(rows, key=len):
        x = dict(row)
        while x:
            i = min(x)
            if i not in B:
                v = x[i]
                B[i] = {k: r / v for k, r in x.items()}
                break
            addrow(x, B[i], -x[i])
    return B


def null(B, n):
    indexes = sorted(B, reverse=True)
    for k in range(n):
        if k in B:
            continue
        z = {k: Q(1)}
        for i in indexes:
            if i >= k:
                continue
            v = sum(z.get(j, 0) * c for j, c in B[i].items())
            if v:
                z[i] = -v
        yield z


def dot(x, y):
    return sum(v * y.get(i, 0) for i, v in x.items())


def transpose(rows, n):
    T = [{} for _ in range(n)]
    for i, row in enumerate(rows):
        for j, v in row.items():
            T[j][i] = v
    return T


def primitive(v):
    m = lcm(*(x.denominator for x in v.values()))
    A = {k: int(x * m) for k, x in v.items() if x}
    g = gcd(*A.values())
    return {k: x // g for k, x in sorted(A.items())}


def detect(h, r, a, show):
    cols = space(h, a, r)
    n = len(cols)
    M = list(mat(h, a, r))
    R = list(raising(h, a, 0, r)) + list(raising(h, a, 1, r))
    D = transpose(mat(h - 1, a, r), len(space(h - 1, a, r)))
    A = reduce(M + R)
    B = reduce(D)
    cand = []
    for u in null(A, n):
        X = u.copy()
        while X:
            i = min(X)
            if i not in B:
                cand.append(u)
                break
            addrow(X, B[i], -X[i])
    assert cand
    u = primitive(min(cand, key=len))
    y = primitive(min((y for y in null(B, n) if dot(u, y)), key=len))
    q = dot(u, y)
    assert q and not any(dot(u, x) for x in M + R) and not any(dot(y, x) for x in D)
    print(h, r, a, n, len(u), len(y), q)
    if show:
        for name, X in (("cocycle", u), ("cycle", y)):
            for i, t in X.items():
                print(name, t, *cols[i])


def main():
    parser = ArgumentParser()
    parser.add_argument("--terms", action="store_true")
    show = parser.parse_args().terms
    print("h r highest-weight weight-space monomials cycle-terms pairing")
    detect(4, 0, (10, -2, -2), show)
    for a in L:
        detect(5, 0, a, show)
    detect(5, 0, (14, -2, -3), show)
    for k in (10, 11, 12):
        detect(4, 1, (k, -2, -3), show)


if __name__ == "__main__":
    main()
