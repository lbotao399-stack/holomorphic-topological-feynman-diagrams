"""Characters for the five-quadratic test, with weights in increasing order."""

from collections import Counter
from functools import cache
from itertools import (
    combinations,
    combinations_with_replacement,
    pairwise,
    permutations,
    product,
)

assert __debug__
P = range(5)


@cache
def field(k):
    """Homogeneous fields with zero divergence."""
    c = Counter()
    for i in P:
        for j in combinations_with_replacement(P, k):
            c[tuple((i == a) - j.count(a) for a in P)] += 1
    for j in combinations_with_replacement(P, k - 1):
        c[tuple(-j.count(a) for a in P)] -= 1
    return +c


def ch(t):
    return -sum(sorted(t)[:2])


def mul(a, b, h):
    T = Counter()
    for v, f in a.items():
        for w, g in b.items():
            t = tuple(x + y for x, y in zip(v, w))
            if ch(t) >= h:
                T[t] += f * g
    return T


S = [(p, (-1) ** sum(i > j for i, j in combinations(p, 2))) for p in permutations(P)]


def mult(T):
    """Weyl alternation. Retain zero multiplicities at actual torus weights."""
    U = {}
    for w in T:
        if w != tuple(sorted(w)):
            continue
        z = sum(q * T[tuple(w[i] + i - p[i] for i in P)] for p, q in S)
        assert z >= 0
        U[w] = z
    return U


@cache
def exterior(k, n):
    T = [Counter() for j in range(n + 1)]
    T[0][(0,) * 5] = 1
    for v, count in field(k).items():
        for r in range(count):
            for i in range(n, 0, -1):
                for w, z in T[i - 1].items():
                    t = tuple(x + y for x, y in zip(v, w))
                    T[i][t] += z
    return T[n]


@cache
def eul(n, h=7):
    def gen(t, k):
        if t == 0:
            yield ()
            return
        for j in range(k, t + 1):
            for part in gen(t - j, j):
                yield (j,) + part

    C = {}
    for g in gen(n, 1):
        t = sum(j + 1 for j in g)
        if t < h:
            continue
        b = Counter({(0,) * 5: 1})
        for j, q in Counter(g).items():
            t -= (j + 1) * q
            b = mul(b, exterior(j + 1, q), h - t)
        C[g] = mult(b)
    A = Counter()
    for g, character in C.items():
        for w, f in character.items():
            A[w] += f * (-1) ** (n - len(g))
    return C, A


@cache
def mu(h, w):
    """Weight multiplicity by restriction through interlacing rows."""
    if sum(h) != sum(w):
        return 0
    if len(w) == 1:
        return 1
    if sum(w[:2]) < sum(h[:2]) or w[0] < h[0] or h[-1] < w[-1]:
        return 0
    return sum(
        mu(v, w[:-1])
        for v in product(*(range(i, j + 1) for i, j in pairwise(h)))
        if sum(v) == sum(w[:-1])
    )


@cache
def gen(n, cut=7):
    C, A = eul(n, cut)
    assert min(A.values()) >= 0
    return C[(1,) * n], A


@cache
def b(n, w, cut):
    H, A = gen(n, cut)

    def con(C):
        return sum(
            f for h, f in C.items() if all(h[i] <= w[i] <= h[i + 1] for i in range(4))
        )

    return con(H), con(A)


def target(n, w, p, cut=7):
    m = 0
    k = 0
    for i in range(4):
        a = list(w)
        a[i] += 1 if p else -1
        if a != sorted(a):
            continue
        x, y = b(n, tuple(a), cut)
        m += x
        k += y
    return m, k


def pure(n):
    C, A = eul(n, max(7, 2 * n - 3))
    for w in sorted(A):
        a, b, c, d = [
            sum(
                mu(h, w) * k
                for g, M in C.items()
                if len(g) == n - r
                for h, k in M.items()
            )
            for r in range(4)
        ]
        k = sum(mu(h, w) * max(v, 0) for h, v in A.items())
        yield w, (a, b, c, d, k)


def report():
    for n in (4, 5, 6):
        for w, d in pure(n):
            print(n, *w, *d)
    print(0)
    for p in (0, 1):
        seen = set()
        for h in gen(5)[0].keys() | gen(4)[0].keys():
            for w in product(*(range(i, j + 1) for i, j in pairwise(h))):
                for i in range(4):
                    u = list(w)
                    u[i] += 1 if not p else -1
                    if u == sorted(u) and -u[0] - u[1] >= 7 + p:
                        seen.add(tuple(u))
        for w in sorted(seen):
            h, hk = target(5, w, p)
            f, fk = target(4, w, p)
            assert fk <= hk <= h
            if h:
                print(p, *w, h, hk, f, fk)


if __name__ == "__main__":
    report()
