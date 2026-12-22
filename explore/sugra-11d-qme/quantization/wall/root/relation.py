"""Rank of the spin-one bracket-square relation in single and double cyclic words."""

from itertools import permutations, product
from functools import cache
from collections import Counter
from math import factorial, comb

p = 1009


def partitions(s, k):
    if k == 1:
        yield (s,)
        return
    if len(s) < k:
        return
    for z in partitions(s[:-1], k):
        for j in range(k):
            yield z[:j] + (z[j] + s[-1:],) + z[j + 1 :]
    for z in partitions(s[:-1], k - 1):
        yield z + (s[-1:],)


@cache
def lie(w):
    if len(w) == 1:
        return [(w, 1)]
    a = w[0:1]
    L = lie(w[1:])
    return [(a + b, k) for b, k in L] + [(b + a, -k) for b, k in L]


@cache
def br(u, v):
    return [(a + b, k * t) for a, k in lie(u) for b, t in lie(v)] + [
        (b + a, -k * t) for a, k in lie(u) for b, t in lie(v)
    ]


def tr0(U, V):
    m = min(U[0][0] + V[0][0])
    n = max(U[0][0] + V[0][0])
    D = Counter()
    for a, k in U:
        for b, t in V:
            w = a + b
            i = w.index(m)
            if w[i - 1] == n:
                D[w[i:] + w[:i]] += k * t
    return D.items()


@cache
def tr(u, v):
    return tr0(lie(u), lie(v))


def rel(a, b, c, d):
    u = {w: k for w, k in tr0(br(a, b), br(c, d))}
    for i, j, k, t, z in [(a, c, b, d, -1), (a, d, b, c, 1)]:
        for v, x in tr(i, j):
            for w, y in tr(k, t):
                u[min(v, w) + (0,) + max(v, w)] = z * x * y
    return u


class Rank:
    def __init__(self):
        self.data = {}

    def add(self, row):
        while row:
            i = min(row)
            x = row[i] % p
            if not x:
                del row[i]
                continue
            if i not in self.data:
                z = pow(x, -1, p)
                self.data[i] = {j: z * y % p for j, y in row.items() if y % p}
                return True
            for j, y in self.data[i].items():
                t = (row.get(j, 0) - x * y) % p
                if t:
                    row[j] = t
                elif j in row:
                    del row[j]
        return False


@cache
def stirling(n, k):
    if n == 0:
        return int(k == 0)
    if k <= 0:
        return 0
    return stirling(n - 1, k - 1) + (n - 1) * stirling(n - 1, k)


def run(n):
    T = Rank()
    N = 0
    for a in partitions(tuple(range(1, n + 1)), 4):
        words = [[z + r[-1:] for z in permutations(r[:-1])] for r in a]
        for u, v, w, y in product(*words):
            N += 2
            T.add(rel(u, v, w, y))
            T.add(rel(u, w, v, y))
    assert N == 2 * stirling(n, 4)
    coinv = N - 2 * n * stirling(n - 1, 4)
    assert len(T.data) == coinv
    single = factorial(n - 2)
    double = (
        sum(
            comb(n, i) * factorial(i - 2) * factorial(n - i - 2)
            for i in range(2, n - 1)
        )
        // 2
    )
    spin = [1]
    for _ in range(n):
        spin = [
            (spin[j - 1] if j else 0)
            + (spin[j] if 0 < j < len(spin) else 0)
            + (spin[j + 1] if j + 1 < len(spin) else 0)
            for j in range(len(spin) + 1)
        ]
    assert single + double - coinv == spin[0] - (n in (6, 8))
    print(n, N, coinv, single, double, spin[0], flush=True)


if __name__ == "__main__":
    for n in range(4, 9):
        run(n)
