"""Generic creation projection and the fourth exterior power in D8."""

import itertools as it
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb

sq = ((25, 0, 0), (0, 0, 25), (-9, -12, -16), (-16, 12, -9))
assert tuple(map(sum, zip(*sq))) == (0, 0, 0)


def det(t):
    (a, b, c), (d, e, f), (g, h, i) = t
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


minors = [det(t) for t in it.combinations(sq, 3)]
assert {abs(t) for t in minors} == {7500}
print("25 times the four squares, three-column minors", minors)
N = 8
rho = tuple(reversed(range(N)))


@cache
def sweight(m):
    # ordered 4-tuples, all chiral, negative signs even in each factor
    # compute four distinct using inclusion-exclusion on equalities
    def raw(parts):
        ops = Counter()
        for signs in it.product((1, -1), repeat=len(parts)):
            ops[sum(a * b for a, b in zip(parts, signs)), signs] += 1
        d = Counter({(1,) * len(parts): 1})
        for v in m:
            n = Counter()
            for (w, sgns), c in ops.items():
                if w != 2 * v:
                    continue
                for curr, count in d.items():
                    n[tuple(a * b for a, b in zip(curr, sgns))] += c * count
            d = n
        return d[(1,) * len(parts)]

    return (
        raw((1, 1, 1, 1))
        - 6 * raw((2, 1, 1))
        + 3 * raw((2, 2))
        + 8 * raw((3, 1))
        - 6 * raw((4,))
    ) // 24


def dominant(w):
    a = sorted(map(abs, w), reverse=True)
    if sum(v < 0 for v in w) % 2:
        a[-1] *= -1
    return tuple(a)


def multiplicity(mu):
    t = tuple(a + b for a, b in zip(mu, rho))

    def terms(used, w, sign):
        k = len(w)
        if k == N:
            return sign * sweight(dominant([a - b for a, b in zip(t, w)]))
        c = 0
        for i in range(N):
            if used & (1 << i):
                continue
            for j in [i, -i] if i else [0]:
                if abs(t[k] - j) > 2:
                    continue
                c += terms(
                    used | 1 << i,
                    w + (j,),
                    sign * (-1) ** (used & ((1 << i) - 1)).bit_count(),
                )
        return c

    return terms(0, (), 1)


def dimension(mu):
    t = tuple(a + b for a, b in zip(mu, rho))
    d = 1
    for i, j in it.combinations(range(N), 2):
        d *= F(t[i] ** 2 - t[j] ** 2, rho[i] ** 2 - rho[j] ** 2)
    return int(d)


s = 0
for v in it.combinations_with_replacement(range(3), N):
    for e in [1, -1] if v[0] else [1]:
        mu = tuple(reversed(v[1:])) + (v[0] * e,)
        if sum(mu) % 2:
            continue
        m = multiplicity(mu)
        assert m >= 0
        if m:
            d = dimension(mu)
            s += m * d
            print(mu, m, d)

print(s, comb(128, 4))

assert s == comb(128, 4)
