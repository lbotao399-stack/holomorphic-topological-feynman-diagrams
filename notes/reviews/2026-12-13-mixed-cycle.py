"""Cubic normal Taylor traces by Euler divided differences and quartic restoration."""

from fractions import Fraction as F
from itertools import permutations, product
from math import prod, factorial, comb
from functools import cache
import json

orders = tuple(permutations(range(3)))


def sign(w):
    return (-1) ** sum(w[i] > w[j] for i in range(len(w)) for j in range(i + 1, len(w)))


def gaps(l):
    for p in orders:
        if sign(p) < 0:
            # A=E12, B=E21, C=E11 have trace one on even words and zero otherwise.
            continue
        for g in product(range(l), repeat=3):
            if tuple(sorted(g)) == g:
                yield tuple(tuple(x for x, y in zip(p, g) if y == j) for j in range(l))


@cache
def dd(word, d, q):
    levels = [0]
    for i in word:
        levels.append(levels[-1] + d[i])
    return prod(d[i] for i in word) * sum(
        q**a / prod(b - a for b in levels if b != a) for a in levels
    )


def coefficients(d, q):
    l = len(q)
    den = prod(1 - prod(q[j] ** d[j][i] for j in range(l)) for i in range(3))
    num = {p: F(0) for p in orders}
    for words in gaps(l):
        factor = prod(dd(w, tuple(D), Q) for w, D, Q in zip(words, d, q))
        path = []
        for i in range(3):
            g = next(j for j, w in enumerate(words) if i in w)
            path.append(
                [
                    prod(
                        q[j % l] ** d[j % l][i]
                        for j in range(g + 1, g + ((k - g) % l or l))
                    )
                    for k in range(l)
                ]
            )
        for p in orders:
            num[p] += factor * prod(path[i][k] for k, i in enumerate(p))
    return den, sum(num.values()), sum(sign(p) * v for p, v in num.items()) / 3


def determinant(d):
    return sum(sign(p) * prod(d[i][p[i]] for i in range(3)) for p in orders)


def uv(d, r):
    # q_j=x^r_j. One unit with coordinate i crosses each edge at most once.
    D = sum(sum(row) * R for row, R in zip(d, r))
    vals = [coefficients(d, [F(x) ** R for R in r]) for x in range(D + 2)]
    out = []
    for v in zip(*vals):
        # Newton interpolation in x=1+h, fraction-free over integers for the factorial.
        delta = list(v[1:])
        poly = [0] * 4
        weight = [1, 0, 0, 0]
        while delta:
            k = len(v) - 1 - len(delta)
            for j in range(4):
                poly[j] += delta[0] * weight[j] / factorial(k)
            delta = [b - a for a, b in zip(delta, delta[1:])]
            weight = [(weight[j - 1] if j else 0) - k * weight[j] for j in range(4)]
        assert sum((-1) ** j * comb(D + 1, j) * v[j] for j in range(D + 2)) == 0
        assert poly[:3] == [0] * 3
        out.append(poly[3])
    scaled = [[R * x for x in row] for row, R in zip(d, r)]
    assert out[0] == -prod(map(sum, zip(*scaled)))
    assert out[1] == 3 * (out[0] - determinant(scaled)) and out[2] == 0
    return dict(rates=d, times=r, cubic_log_excess=str(out[1] / (3 * out[0]) - 1))


def restoration(x, y):
    # Two copies of each matrix. The trace of E12,E21 vanishes except on alternating words.
    R = F(0)
    for seq in set(permutations([0, 0, 1, 1])):
        if any(a == b for a, b in zip(seq, seq[1:])):
            continue
        for g in product(range(len(x)), repeat=4):
            if tuple(sorted(g)) != g:
                continue
            R += (
                24
                * prod((x, y)[a][i] for a, i in zip(seq, g))
                / prod(factorial(g.count(i)) for i in set(g))
            )
    return R


def variance(x, y):
    t = F(0)
    first = F(0)
    second = F(0)
    for u, v in zip(x, y):
        s = t + v - u
        first += u * (s + t) / 2
        second += u * (s * s + s * t + t * t) / 3
        t = s
    assert not t
    return second - first * first


if __name__ == "__main__":
    terms = []
    for triple in [(1, 1, 1), (1, 2, 3), (4, 2, 1), (1, 2, 6), (5, 7, 9)]:
        q = [F(1, n + 1) for n in triple]
        den, _, a = coefficients([[1] * 3] * 3, q)
        assert a / den == prod(1 - t for t in q) / (1 - prod(q))
        terms.append(str(a / den))
    cubic = [
        uv(d, t)
        for d in [
            [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
            [[1, 2, 3], [3, 1, 1], [4, 3, 4]],
            [[2, 1, 1], [1, 2, 1], [1, 1, 2]],
            [[1, 1, 2], [1, 2, 1], [2, 1, 1]],
            [[1, 2, 3], [2, 1, 2], [4, 1, 1]],
        ]
        for t in [(1, 1, 1), (1, 2, 3)]
    ]
    quartic = []
    for l in (2, 3, 4):
        pairs = list(product(range(1, 3), repeat=l))
        for a, b in product(pairs, repeat=2):
            x, y = [[F(u, sum(v)) for u in v] for v in (a, b)]
            R = restoration(x, y)
            assert R == 2 - 24 * variance(x, y)
            assert (R == 2) == (x == y)
            quartic.append(R)
    print(
        json.dumps(
            dict(
                affine=terms,
                cubic=cubic,
                quartic_pairs=len(quartic),
                quartic_equal=quartic.count(2),
                quartic_min=str(min(quartic)),
            ),
            indent=1,
        )
    )
