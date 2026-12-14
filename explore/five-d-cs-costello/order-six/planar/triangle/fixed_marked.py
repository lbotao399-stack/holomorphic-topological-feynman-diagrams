"""Positive rational moments of a marked chain along a fixed exterior side."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, factorial, prod
import json

from marked import moment as previous


@cache
def rise(x, n):
    return prod(x + i for i in range(n))


def beta_ratio(a, b, u, v):
    return Q(rise(a, u) * rise(b, v), rise(a + b, u + v))


@cache
def transition(a, b, c, m):
    row = tuple(
        comb(m, k)
        * beta_ratio(c, b, m - k, k)
        * Q(rise(a, k) * rise(a + b + c, m), rise(a + b + c, k) * rise(a + c, m))
        for k in range(m + 1)
    )
    assert sum(row) == 1
    return row


def bare(h):
    return Q(2 * 12**h, factorial(2 * h) * factorial(2 * h + 2))


def terminal(h, m):
    return bare(h) * prod(
        Q(rise(Q(h + j, 2), m), rise(Q(2 * h + j, 2), m)) for j in range(1, 5)
    )


@cache
def integral(d, g):
    h = len(g)
    u = bare(h) * rise(h, sum(d[1:])) / prod(rise(3, d[i] + d[i + 1]) for i in range(h))
    mix = {0: Q(1)}
    ell = 0
    for i in range(1, h):
        ell += d[i - 1] - g[i - 1]
        z = sum(d[i + 1 :])
        v = d[i - 1] + d[i]
        x = Q(i, 2)
        a, b, c = x + ell, h - x + z, Q(5, 2) + d[i]
        u *= beta_ratio(x, Q(5, 2), ell, d[i]) * beta_ratio(h - x, 3, z, v)
        new = Counter()
        for j, q in mix.items():
            for k, p in enumerate(transition(a, b, c, j + g[i - 1])):
                new[k] += q * p
        mix = new
    if h == 1:
        return u
    r = d[h - 1] + d[h]
    out = Q()
    for k, p in mix.items():
        t = r + ell + k
        out += p * Q(
            rise(3, r) * rise(h + Q(5, 2), t),
            rise(Q(h, 2) + 3, r) * rise(Q(h + 5, 2), t),
        )
    return u * out


@cache
def split(row):
    # Allocate side powers to later slope differences.
    h = len(row)
    q = Counter({(0,) * h: 1})
    for i, d in enumerate(row):
        for _ in range(d):
            w = Counter()
            for g, n in q.items():
                for j in range(i, h):
                    # Advancing the exponent includes its Laplace factorial.
                    w[g[:j] + (g[j] + 1,) + g[j + 1 :]] += n * (1 + g[j])
            q = w
    return q


def moment(row):
    assert len(row) % 2 and len(row) >= 3 and min(row) >= 0
    a, b = tuple(row[:-1:2]), tuple(row[1:-1:2])
    d = tuple(x + y for x, y in zip(a, b)) + (row[-1],)
    terms = Counter()
    for g, m in split(a).items():
        for k, n in split(b).items():
            terms[tuple(x + y for x, y in zip(g, k))] += m * n
    return sum(q * integral(d, g) for g, q in terms.items())


def check(h, degree):
    totals = Counter()
    examples = {}
    digest = sha256()
    count = 0
    for n in range(degree + 1):
        for i in combinations_with_replacement(range(2 * h + 1), n):
            row = tuple(i.count(j) for j in range(2 * h + 1))
            x = moment(row)
            assert x > 0
            if h == 2:
                assert -3 * x == previous((row[0], row[1], row[4], row[2], row[3]))
            if row[-1] == n:
                assert x == terminal(h, n)
            totals[n] += x * factorial(n) / prod(factorial(k) for k in row)
            if len(set(i)) <= 1 and n <= 2:
                examples[",".join(map(str, i)) or "bare"] = str(x)
            digest.update(f"{i} {x}\n".encode())
            count += 1
    assert all(x == bare(h) for x in totals.values())
    return dict(
        h=h,
        degree=degree,
        count=count,
        single_displays=examples,
        sha256=digest.hexdigest(),
    )


def run():
    for h in range(1, 15):
        for m in range(13):
            assert moment((0,) * (2 * h) + (m,)) == terminal(h, m)
    out = []
    for h, k in ((2, 6), (4, 4), (6, 4)):
        out.append(check(h, k))
        split.cache_clear()
        integral.cache_clear()
    d4 = 3 * sum(moment([2 * int(i == j) for i in range(9)]) for j in range(9))
    d6 = -3 * bare(6)
    d2s4 = -Q(733, 180180)
    d2s22 = -Q(7, 5850)
    a2 = -Q(1, 40)
    rational = d6 + a2 * d4 + Q(383723, 27216000) * d2s4 + a2 * a2 * d2s22
    pi2 = -Q(130727, 92897280) * d2s4
    return dict(moments=out, D4_S2=str(d4), D6_1=str(d6), U6=[str(rational), str(pi2)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
