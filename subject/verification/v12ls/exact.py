"""Sparse fraction-free row elimination over the rationals."""

import heapq
from collections import defaultdict
from functools import cache
from math import gcd, lcm

from flint import fmpq
from flint import fmpq_mat as Mat
from invariants import records


def reduced(row):
    if not row:
        return row
    g = gcd(*row.values())
    if g != 1:
        return {i: x // g for i, x in row.items()}
    return row


def clear(r):
    d = lcm(*(int(x.q) for x in r.values()))
    return reduced({i: int((x * d).p) for i, x in r.items()})


def eliminate(rows, n, ret=False):
    M = [clear(r) for r in rows]
    col = defaultdict(set)
    heap = []
    for i, r in enumerate(M):
        if r:
            heap.append((len(r), i))
        for j in r:
            col[j].add(i)
    heapq.heapify(heap)
    rs = []
    cs = set()
    while heap:
        size, i = heapq.heappop(heap)
        if len(M[i]) != size:
            continue
        r = M[i]
        j = min(r, key=lambda j: (len(col[j]), abs(r[j]), j))

        for a in r:
            col[a].remove(i)
        for k in sorted(col[j]):
            w = M[k]
            d = gcd(w[j], r[j])
            x, y = r[j] // d, w[j] // d
            if abs(x) != 1:
                for p in w:
                    w[p] *= x
            elif x == -1:
                y = -y
            for p, t in r.items():
                if p in w:
                    w[p] -= y * t
                    if not w[p]:
                        del w[p]
                        col[p].remove(k)
                else:
                    w[p] = -y * t
                    col[p].add(k)
            if w:
                M[k] = reduced(w)
                heapq.heappush(heap, (len(w), k))
        rs.append((i, j, r if ret else {}))
        cs.add(j)
        M[i] = {}
    assert not any(M)
    return rs, sorted(set(range(n)) - cs)


def combination(row, mat):
    z = defaultdict(fmpq)
    for i, a in row.items():
        for j, b in mat[i].items():
            z[j] += a * b
    return {k: v for k, v in z.items() if v}


def productmat(A, B):
    return [combination(row, B) for row in A]


def augment(A, B, n):
    return [r | {i + n: v for i, v in s.items()} for r, s in zip(A, B, strict=True)]


def kernel(A, n):
    echelon, free = eliminate(A, n, True)
    X = [{} for _ in range(n)]
    for i, j in enumerate(free):
        X[j][i] = fmpq(1)
    for k, j, r in reversed(echelon):
        v = r.pop(j)
        X[j] = {c: -z / v for c, z in combination(r, X).items()}
    assert not any(productmat(A, X))
    return X, len(free)


@cache
def inverse(t):
    probes, table = records(t)
    d = len(probes)
    M = Mat(d, d)
    for i, k in enumerate(probes):
        for j, v in table[k]:
            M[i, j] = v
    N = M.inv()
    return [{j: v for j, v in enumerate(r) if v} for r in N.tolist()]


def convert(S, probe):
    result = []
    for a, u, _ in S.bytype.values():
        H = inverse(u)
        assert len(result) == a
        result.extend(productmat(H, probe[a : a + len(H)]))
    return result


def select(A, cols):
    return [{cols[k]: v for k, v in row.items() if k in cols} for row in A]


def quotient(S, pre, Q):
    B = convert(S, pre)
    assert not any(productmat(Q, B))
    pivots, _ = eliminate(B, 0)
    excluded = {x[0] for x in pivots}
    return {j: i for i, j in enumerate(sorted(set(range(S.n)) - excluded))}


def rank(rows):
    return len(eliminate(rows, 0)[0])


def transpose(rows, n):
    result = [{} for _ in range(n)]
    for i, row in enumerate(rows):
        for j, z in row.items():
            result[j][i] = z
    return result


def check_anticommutator(first, second, third, fourth):
    for a, b in zip(first, third, strict=True):
        assert combination(a, second) == {
            k: -v for k, v in combination(b, fourth).items()
        }
