"""Maximal symmetric length of the one-shifted affine Yangian.

The keys (n, word) encode sigma_2^n * eta^(len(word)-1) in the bracket.
Each word is a sorted tuple of exponent pairs.  No numerical quadrature.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod


def add(out, terms, scale=1, others=(), shift=0):
    for (n, w), c in terms.items():
        out[n + shift, tuple(sorted(w + others))] += scale * c


def ad(out, t, terms, scale):
    for (n, w), c in terms.items():
        for i, y in enumerate(w):
            add(out, bracket(t, y), scale * c, w[:i] + w[i + 1 :], n)


@cache
def bracket(x, y):
    """Direct recurrence from the t30 seed on commutative words."""
    p, q = x
    r, s = y
    i, j = p + q, r + s
    out = Counter()
    if min(i, j) <= 2:
        v = p * s - q * r
        if v:
            out[0, ((p + r - 1, q + s - 1),)] = v
    elif i > j:
        add(out, bracket(y, x), -1)
    elif r:
        # Apply ad(t20)/2 to the bracket with y shifted.
        for (n, w), c in bracket(x, (r - 1, s + 1)).items():
            for h, (u, v) in enumerate(w):
                if v:
                    out[n, tuple(sorted(w[:h] + w[h + 1 :] + ((u + 1, v - 1),)))] += (
                        c * Q(v, s + 1)
                    )
        if q:
            add(out, bracket((p + 1, q - 1), (r - 1, s + 1)), Q(-q, s + 1))
    elif q:
        for (n, w), c in bracket((p + 1, q - 1), y).items():
            for h, (u, v) in enumerate(w):
                if u:
                    out[n, tuple(sorted(w[:h] + w[h + 1 :] + ((u - 1, v + 1),)))] += (
                        c * Q(u, p + 1)
                    )
    elif i == 3:
        out[0, ((2, j - 1),)] = 3 * j
        out[1, ((0, j - 3),)] = Q(j * (j - 1) * (j - 2), 4)
        for h in range(j - 2):
            w = tuple(sorted(((0, h), (0, j - 3 - h))))
            out[0, w] += Q(3 * (h + 1) * (j - 2 - h), 2)
    else:
        t, u = (3, 0), (i - 2, 1)
        ad(out, t, bracket(u, y), Q(1, 3))
        ad(out, u, bracket(t, y), Q(-1, 3))
    return {k: v for k, v in out.items() if v}


@cache
def splits(n, r):
    if r == 1:
        return ((n,),)
    return tuple((h,) + w for h in range(n + 1) for w in splits(n - h, r - 1))


@cache
def beta(i, j):
    return Q(factorial(i - 1) * factorial(j - 1), factorial(i + j - 1))


@cache
def y_terms(y):
    """Expand the last occupied y-slot and merge equal (power, gap) states."""
    # y_i = t_i sum_{j<=i} u_j prod_{j<=k<i}(1-t_k).
    r = len(y)
    if not any(y):
        return {((0,) * r, (0,) * r): 1}
    i = max(j for j, h in enumerate(y) if h)
    src = y_terms(y[:i] + (y[i] - 1,) + y[i + 1 :])
    out = Counter()
    for (powers, gaps), c in src.items():
        for j in range(i + 1):
            p = powers[:j] + (powers[j] + 1,) + powers[j + 1 :]
            g = gaps[:j] + tuple(k + 1 for k in gaps[j:i]) + gaps[i:]
            out[p, g] += c
    return out


@cache
def moment(x, y, e):
    """Integral of prod x_i^x[i] y_i^y[i] (A_i/z)^e[i]."""
    r = len(x)
    total = Q()
    for (power, gap), mult in y_terms(y).items():
        v = Q(mult)
        for i in range(r - 1):
            v *= beta(
                x[i] + y[i] + e[i] + 2,
                r - 1 - i + sum(x[i + 1 :]) + sum(e[i + 1 :]) + gap[i],
            )
            v *= beta(i + 1 + sum(power[: i + 1]) + sum(e[: i + 1]), power[i + 1] + 1)
        total += v
    return total


def predict(r, d, h):
    """Length r of the chamber integral on the two pure input modes."""
    out = Counter()
    for n in range((min(d, h) - 2 * r + 1) // 2 + 1):
        k = 2 * r - 1 + 2 * n
        for powers in splits(n, r):
            e = tuple(2 * m + 1 for m in powers)
            norm = Q(factorial(d) * factorial(h), 4**n * prod(factorial(j) for j in e))
            for x, y in product(splits(d - k, r), splits(h - k, r)):
                w = tuple(sorted(zip(x, y)))
                out[n, w] += norm * moment(x, y, e) / prod(factorial(i) for i in x + y)
    return out


def central_integrals(m):
    """All odd central coefficients from chamber beta moments only."""
    d = 2 * m - 1
    vals = []
    for r in range(1, m + 1):
        total = Q()
        for powers in splits(m - r, r):
            e = tuple(2 * j + 1 for j in powers)
            norm = Q(factorial(d) ** 2, 4 ** (m - r) * prod(factorial(j) for j in e))
            total += norm * moment((0,) * r, (0,) * r, e)
        vals.append(total)
    return vals


def central(m):
    """Factorized central polynomial in ascending word length."""
    c = [Q(1)]
    for j in range(1, m):
        w = Q(2, j * (j + 1))
        c = [i + w * k for i, k in zip(c + [0], [0] + c)]
    return [Q(factorial(2 * m - 1), 4 ** (m - 1)) * v for v in c]


def check(limit):
    print("degree, total bracket terms, central coefficients by increasing length")
    for m in range(1, limit + 1):
        d = 2 * m - 1
        out = bracket((d, 0), (0, d))
        expect = central(m)
        terms = [out[m - r, ((0, 0),) * r] for r in range(1, m + 1)]
        print(d, len(out), *terms, flush=True)
        assert terms == expect == central_integrals(m)
        assert terms[-1] == Q(comb(2 * m, m), 2**m)
    bracket.cache_clear()
    for r in range(2, limit + 1):
        ntests = 0
        for d in range(2 * r - 1, min(2 * r + 2, 2 * limit + 1)):
            for h in range(d, min(2 * r + 3, 2 * limit + 2)):
                actual = {
                    k: v for k, v in bracket((d, 0), (0, h)).items() if len(k[1]) == r
                }
                target = predict(r, d, h)
                assert actual == target, (r, d, h, Counter(actual) - target)
                ntests += len(actual)
        print("length", r, "checked", ntests, flush=True)
        bracket.cache_clear()
        moment.cache_clear()
        y_terms.cache_clear()


if __name__ == "__main__":
    check(8)
