"""Singlets of the positive-jet complex by permutation traces."""

from collections import Counter
from itertools import permutations, product
from functools import lru_cache
from math import comb, factorial, prod
from fractions import Fraction


def types(n, start=1):
    if not n:
        yield ()
    for i in range(start, n + 1):
        for t in types(n - i, i):
            yield (i,) + t


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def denom(t):
    return prod(j**m * factorial(m) for j, m in Counter(t).items())


@lru_cache(None)
def sl3(t):
    c = Counter({(0, 0, 0): 1})
    r = {(0, 0, 0): 2}
    r.update({k: 1 for k in permutations((-1, 0, 1))})
    for j in t:
        new = Counter()
        for x, m in c.items():
            for y, d in r.items():
                new[tuple(a + j * b for a, b in zip(x, y, strict=True))] += m * d
        c = new
    d = sum(
        sign(p) * c[tuple(i - a for i, a in enumerate(p))]
        for p in permutations(range(3))
    )
    return d


@lru_cache(None)
def jet0(t, k, balanced):
    # all jets including the undifferentiated one
    h = [1, -int(balanced)] + [0] * (k + 2)
    for a in t:
        for i in range(a, len(h)):
            h[i] += h[i - a]
    return sum(
        sign(p) * prod(h[k + i - a] if k + i >= a else 0 for i, a in enumerate(p))
        for p in permutations(range(4))
    )


@lru_cache(None)
def jets(t, k, balanced):
    if sum(t) > 4 * k:
        return 0
    n = Counter(t)
    ans = 0
    for m in product(*(range(b + 1) for b in n.values())):
        z = tuple(j for j, b in zip(n, m, strict=True) for _ in range(b))
        s = (-1) ** (len(t) - len(z)) * prod(
            comb(a, b) for a, b in zip(n.values(), m, strict=True)
        )
        ans += s * jet0(z, k, balanced)
    return ans


@lru_cache(None)
def sl2(t):
    c = Counter({0: 1})
    for a in t:
        new = Counter()
        for i, j in c.items():
            for k in (-a, 0, a):
                new[i + k] += j
        c = new
    return c[0] - c[1]


def dimension(n, k, balanced=True, positive=True, colour=sl3):
    d = Fraction(0)
    for t in types(n):
        scalar = (jets if positive else jet0)(t, k, balanced)
        if scalar:
            d += Fraction((-1) ** (n - len(t)) * scalar * colour(t), denom(t))
    assert d.denominator == 1 and d >= 0
    return int(d)
