"""Frame and one-hole correction tests for the second Clifford family."""

import sys
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb

cache = lru_cache(None)

p = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
A = range(5)
U = range(2)
frame = {(a, r): 2 * a + r for a in U for r in U}


def basis(m, order):
    for Y in combinations(list(product(U, A)), 2 + 2 * m):
        for D in combinations_with_replacement(combinations(A, 2), 2 - m):
            if sum(i == 4 for u, i in Y) + sum(4 in t for t in D) == 5 - order:
                yield Y, D


def wedge(Y, k):
    if k not in Y:
        y = tuple(sorted(Y + (k,)))
        yield y, (-1) ** y.index(k)


@cache
def step(M, i, j):
    """Infinitesimal derivative in row j of frame column i."""
    Y, D = M
    out = []
    if i == j:
        return [(M, 5 - sum(u == j for a, u in Y) - sum(j in t for t in D))]
    for k, (a, u) in enumerate(Y):
        if u == j:
            for y, s in wedge(Y[:k] + Y[k + 1 :], (a, i)):
                out.append(((y, D), -s * (-1) ** k))
    for z, t in enumerate(D):
        if j in t and i not in t:
            d = tuple(sorted(x if x != j else i for x in t))
            out.append(
                (
                    (Y, tuple(sorted(D[:z] + D[z + 1 :] + (d,)))),
                    -((-1) ** (t.index(j) + d.index(i))),
                )
            )
    return out


def raise3(M):
    # Y_{a,i}∂B_{ar,i}
    for r in U:
        for a in U:
            for j in A:
                for (Y, D), s in step(M, frame[a, r], j):
                    for y, z in wedge(Y, (a, j)):
                        yield (r, y, D), s * z


def sl(M):
    # diagonal SL2 B matrix constraint: Y in standard, D scalar, B in UxU^*
    Y, D = M
    for a, b in [(0, 1), (1, 0)]:
        for i in U:
            for N, t in step(M, frame[b, i], frame[a, i]):
                yield (a, N), t
            for N, t in step(M, frame[i, a], frame[i, b]):
                yield (a, N), -t
        for k, (v, i) in enumerate(Y):
            if v == b:
                for y, s in wedge(Y[:k] + Y[k + 1 :], (a, i)):
                    yield (a, (y, D)), s * (-1) ** k


def rank(B, ops):
    d = {}
    for M in B:
        z = defaultdict(int)
        for op in ops:
            for k, t in op(M):
                z[(op.__name__, k)] += t
        z = {k: v % p for k, v in z.items() if v % p}
        while z:
            i = min(z)
            if i not in d:
                s = pow(z[i], -1, p)
                d[i] = {k: v * s % p for k, v in z.items()}
                break
            s = z[i]
            for k, v in d[i].items():
                r = (z.get(k, 0) - s * v) % p
                if r:
                    z[k] = r
                else:
                    z.pop(k, None)
    return len(d)


def chi(a, b, i):
    if a > b:
        a, b = b, a
    if i < 2 and a == 0:
        return (b, 1, i + 2), -1
    return (a, b, i), 1


@cache
def e3(L):
    """One column per ordinary head and exterior (L-1)-subset of Y."""
    piv = {}
    for a in U:
        for Y in combinations(list(product(U, A)), L - 1):
            r = defaultdict(int)
            for u, i in product(U, A):
                for y, c in wedge(Y, (u, i)):
                    x, t = chi(a, u, i)
                    r[(x, y)] += c * t
            r = {k: t % p for k, t in r.items() if t % p}
            while r:
                k = min(r)
                if k not in piv:
                    z = pow(r[k], -1, p)
                    piv[k] = {order: v * z % p for order, v in r.items()}
                    break
                z = r[k]
                for order, v in piv[k].items():
                    t = (r.get(order, 0) - z * v) % p
                    if t:
                        r[order] = t
                    else:
                        r.pop(order, None)
    return piv


@cache
def project(x, y):
    piv = e3(len(y))
    r = defaultdict(int)
    r[x, y] = 1
    for k in sorted(piv):
        if k in r:
            z = r[k]
            for order, v in piv[k].items():
                t = (r.get(order, 0) - z * v) % p
                if t:
                    r[order] = t
                else:
                    r.pop(order, None)
    return list(r.items())


def cap(M):
    """The removed head a is paired with tail a. The skew pair is (u,v)."""
    for a, v, i, j in product(U, U, A, A):
        if i == j:
            continue
        u = 1 - v
        x, t = chi(a, u, i)
        for (Y, D), s in step(M, frame[v, a], j):
            d = tuple(sorted(D + ((min(i, j), max(i, j)),)))
            for k, r in project(x, Y):
                yield (d, k), t * s * r * (-1) ** (u + (i > j))


if __name__ == "__main__":
    assert p in (1009, 997)
    print("prime", p)
    print("Y count, correction columns, correction rank")
    for L in [2, 4, 6]:
        n = 2 * comb(10, L - 1)
        print(L, n, len(e3(L)))
        assert n == len(e3(L))
    print("m order frame rank_before_cap rank_after_cap")
    for m in range(3):
        for order in range(m + 1, 6, 2):
            B = list(basis(m, order))
            a = rank(B, [sl, raise3])
            b = rank(B, [sl, raise3, cap])
            print(m, order, len(B), a, b)
            assert b == len(B)
