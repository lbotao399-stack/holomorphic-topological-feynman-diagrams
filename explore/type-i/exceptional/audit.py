"""Independent Weyl reflection dimensions and signed SO12 minor ranks."""

import json
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
from random import Random

import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

C = [[2 * int(i == j) for j in range(8)] for i in range(8)]
for i, j in [(i, i + 1) for i in range(6)] + [(2, 7)]:
    C[i][j] = C[j][i] = -1


def refl(v, i):
    return tuple(a - b * v[i] for a, b in zip(v, C[i]))


roots = set(map(tuple, C))
todo = list(roots)
while todo:
    v = todo.pop()
    for i in range(8):
        w = refl(v, i)
        if w not in roots:
            roots.add(w)
            todo.append(w)
assert len(roots) == 240
one = {(0,) * 8: 1}


@lru_cache(None)
def adams(v, p):
    out = defaultdict(int)
    out[v] = 8
    for alpha in roots:
        w = tuple(x + 1 + p * y for x, y in zip(v, alpha))
        s = 1
        while min(w) < 0:
            if 0 in w:
                break
            i = w.index(min(w))
            w = refl(w, i)
            s = -s
        if 0 not in w:
            out[tuple(x - 1 for x in w)] += s
    return {x: y for x, y in out.items() if y}


def powers(base, n, exterior=False):
    polys = [base]
    for j in range(1, n + 1):
        acc = defaultdict(int)
        for p in range(1, j + 1):
            sign = -1 if exterior and p % 2 == 0 else 1
            for v, m in polys[j - p].items():
                for w, k in adams(v, p).items():
                    acc[w] += sign * k * m
        assert all(x >= 0 and x % j == 0 for x in acc.values())
        polys.append({v: k // j for v, k in acc.items() if k})
    return polys


sym = powers(one, 6)
alt = powers(one, 5, True)
right = [powers(alt[k], 5 - k) for k in range(6)]


def scalar(i, j, k):
    if min(i, j) < k:
        return 0
    return sum(x * sym[i - k].get(w, 0) for w, x in right[k][j - k].items())


def gram(i, j, k):
    # select odd current derivatives, then choose degree of the mixed Gram entry
    if min(i, j) < k:
        return 0
    n = 0
    for a, b in product([0, 1], repeat=2):
        if a + b != k:
            continue
        for u in range(i + 1):
            for v in range(j + 1):
                if i - 2 * a - b - 2 * u == j - a - 2 * b - 2 * v >= 0:
                    n += 1
    return n


def highest(f, i, j, k):
    return f(i, j, k) - f(i + 1, j - 1, k)


P = 1013
rd = Random(112004)


def skew(N):
    x = np.array(
        [[rd.randrange(P) for _ in range(N)] for _ in range(N)], dtype=np.int64
    )
    return (x - x.T) % P


def lie(x, y):
    h = x @ y
    return (h - h.T) % P


def rank(A):
    R = 0
    for j in range(A.shape[1]):
        for i in range(R, A.shape[0]):
            if A[i, j]:
                A[[R, i]] = A[[i, R]]
                A[R] = (pow(int(A[R, j]), -1, P) * A[R]) % P
                A[R + 1 :] = (A[R + 1 :] - A[R + 1 :, [j]] * A[R]) % P
                R += 1
                break
    return R


def check(key, cols):
    i, j, k = map(int, key)
    terms = []
    for code in cols:
        sizes, order = (list(map(int, w)) for w in code.split("-"))
        assert sum(sizes) == i + j - k and sorted(order) == list(range(i + j - k))
        blocks = []
        for n in sizes:
            blocks.append(order[:n])
            order = order[n:]
        terms.append(blocks)
    A = []
    for _ in range(len(cols) + 2):
        v = [skew(12) for _ in range(k + 1)]
        v.append(lie(v[0], v[1]))

        @lru_cache(None)
        def block(args, v=tuple(v)):
            z = v[args[-1]]
            for t in reversed(args[1:-1]):
                z = lie(v[t], z)
            return int(-np.sum(z * v[args[0]])) % P

        row = [0] * len(cols)
        for pairs in product([(0, 1), (1, 0)], repeat=j - k):
            for odd in permutations(range(2, k + 2)):
                ev = [0] * (i - j) + [z for pair in pairs for z in pair] + list(odd)
                inversions = sum(
                    odd[a] > odd[b] for a in range(k) for b in range(a + 1, k)
                )
                sign = (-1) ** (inversions + pairs.count((1, 0)))
                for a, tree in enumerate(terms):
                    val = sign
                    for node in tree:
                        val *= block(tuple(ev[t] for t in node))
                    row[a] = (row[a] + val) % P
        A.append(row)
    return rank(np.array(A, dtype=np.int64))


cases = json.loads(Path(__file__).with_name("forests.json").read_text())
ranks = {key: check(key, cols) for key, cols in cases.items()}
assert all(ranks[k] == len(cases[k]) for k in ranks)
for i in range(6):
    for j in range(i + 1):
        dims = [highest(scalar, i, j, k) for k in range(j + 1)]
        classes = [highest(gram, i, j, k) for k in range(j + 1)]
        rk = [ranks.get(f"{i}{j}{k}", 0) for k in range(j + 2)]
        print(i, j, dims, rk[:-1], classes)
        assert all(m == h + a + b for m, h, a, b in zip(dims, classes, rk, rk[1:]))
print("number of minors", len(cases), "sum of ranks", sum(ranks.values()))
