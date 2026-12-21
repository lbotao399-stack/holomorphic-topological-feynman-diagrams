"""Heat projection of the ordered M2 interval at second order in sigma_3.

The line calculation uses yangian.py and endpoint heat kernels. The bulk replay
is read only after all line coefficients are computed.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import fmpq, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
YANGIAN = run_path(str(HERE / "yangian.py"))

a, b, c, u, v, r = sp.symbols("a b c u v r")
A = (a, b, c)
p = (1, 0)
q = (0, 1)


def add(*ls):
    return tuple(sum(t) for t in zip(*ls))


def neg(x):
    return tuple(-j for j in x)


def scale(s, x):
    return tuple(s * j for j in x)


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def sign(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def masks(i):
    rest = tuple(j for j in range(3) if j != i)
    for n in range(3):
        for t in combinations(rest, n):
            h = tuple(k for k in rest if k not in t)
            yield t, h, (-1) ** (i + len(h) + len(t) * (1 + len(h))) * sign(t + h)


@cache
def signs(words, probes):
    """Read off the missing-coordinate monomials by contracting individual slots."""
    E = (3 * len(words) + len(probes) - 2) // 2
    assert sorted(sum(words, ()) + probes) == list(range(2 * E + 2))
    out = {}
    known = {2 * E: (), 2 * E + 1: ()}
    known.update(
        {f: ((0,) if j == 1 and len(probes) == 3 else ()) for j, f in enumerate(probes)}
    )
    options = [
        [
            (i, t, h, s)
            for i in range(3)
            for t, h, s in masks(i)
            if t == known.get(2 * e, t) and h == known.get(2 * e + 1, h)
        ]
        for e in range(E)
    ]
    for item in product(*options):
        d = dict(known)
        missing = []
        factor = 1
        for j, (i, t, h, s) in enumerate(item):
            missing.append(i)
            d[2 * j] = t
            d[2 * j + 1] = h
            factor *= s
        # Later left
        odd = [j for j in probes[::-1] if not d[j]]
        for word in words:
            local = []
            for f in word:
                if len(d[f]) % 2 == 0:
                    odd.append(f)
                    local.append(-1)
                local.extend(d[f])
            if sorted(i for i in local if i >= 0) != [0, 1, 2]:
                break
            factor *= sign(local)
        else:
            factor *= sign(odd)
            key = tuple(missing)
            out[key] = out.get(key, 0) + factor
    return {key: val for key, val in out.items() if val}


def graph(triple, shape, perm):
    """theta paths A,B,C from left vertex, ending at right (pair) or at the three probes."""
    E = sum(shape)
    left = []
    right = []
    middle = []
    probes = [None] * len(perm)
    currents = []
    T = []
    if triple:
        assert shape == (2, 2, 1)
        # perm[i] is the time rank assigned to path i, starts at zero.
        times = [(0, r, 1)[i] for i in perm]
        mean = sum(t * z for t, z in zip(times, A))
        # If fraction u is from the ghost to the end of the path,
        # I_initial=-u p + weight * weighted injections
        means = [scale(u, p), scale(v, q), (0, 0)]
        sources = [[p], [q], []]
        real = [z * (mean - t) for z, t in zip(A, times)]
    else:
        assert shape in [(1, 3, 2), (2, 2, 2)] and perm in ((0, 1), (1, 0))
        # Third path carries -p-q at the folded root.
        f, g = [(p, q)[i] for i in perm]
        if shape == (1, 3, 2):
            means = [(0, 0), add(scale(u, f), scale(v, g)), (-r, -r)]
            sources = [[], [f, g], []]
        else:
            means = [scale(u, f), scale(v, g), (-r, -r)]
            sources = [[f], [g], []]
        # Real current along the two direct paths with leaves at times 0 and 1
        real = [-a * c, -b * c, c * (a + b)]
    total = add(*means)
    for k, path in enumerate(shape):
        cur = add(scale(A[k], total), neg(means[k]))
        left.append(2 * len(currents))
        for j in range(path):
            currents.append(cur)
            T.append(real[k])
            end = 2 * len(currents) - 1
            if j == path - 1:
                if triple:
                    probes[perm[k]] = end
                else:
                    right.append(end)
            elif not triple and k == 2:
                probes = [end, end + 1]
                cur = add(cur, (-1, -1))
            else:
                ghost = sources[k][j]
                cur = add(cur, ghost)
                middle.append([end, 2 * E + int(ghost == q), end + 1])
    words = [left] + middle + ([right] if right else [])
    return tuple(map(tuple, words)), tuple(probes), currents, T


def vertex(words, probes, currents):
    mom = [j for x in currents for j in [neg(x), x]] + [p, q]
    factors = []
    for word in words:
        x, y, z = map(mom.__getitem__, word)
        assert all(
            not sp.expand(i.subs(c, 1 - a - b) if hasattr(i, "subs") else i)
            for i in add(x, y, z)
        ), (x, y, z)
        factors.append(sp.expand(det(x, y)))
    probe = [mom[i] for i in probes]
    return factors, probe


def integrand(triple, shape, perm):
    words, probes, currents, T = graph(triple, shape, perm)
    weight = signs(words, probes)
    vals = [(t, *x) for t, x in zip(T, currents)]
    orient = sp.factor(
        sum(s * prod(row[i] for row, i in zip(vals, key)) for key, s in weight.items())
    )
    if not triple:
        # Off-diagonal time covariance, up to its common factor -S/2.
        path = [i for i, n in enumerate(shape) for _ in range(n)]
        cov = 0
        for key, sgn in weight.items():
            i, j = [k for k, index in zip(path, key) if index == 0]
            cov += (
                sgn
                * A[i]
                * (int(i == j) - A[j])
                * prod(row[index] for row, index in zip(vals, key) if index)
            )
        assert not sp.expand(cov.subs(c, 1 - a - b))
    factors, probe = vertex(words, probes, currents)
    return orient, factors, probe


@cache
def halfgamma(n):
    # Gamma(n/2) with sqrt(pi) removed when odd.
    assert n > 0
    return Q(1) if n < 3 else (n - 2) * halfgamma(n - 2) / 2


@cache
def B(n, m):
    return halfgamma(n) * halfgamma(m) / halfgamma(n + m)


@cache
def alpha_pair(shape, i, j, k):
    n, m, index = [7 - 2 * s + 2 * h for s, h in zip(shape, (i, j, k))]
    assert (n % 2, m % 2, index % 2) == (1, 1, 1)
    return B(n, m) * B(n + m - 2, index) / 4


@cache
def angle(i, j, k):
    # int a^i b^j c^k atan(sqrt(ab/c))/pi
    # primitive in a = - sum_{h=0}^i C(i,h)(1-b)^(i-h) (-1)^h c^(k+h+1)/(k+h+1).
    ans = Q()
    for h in range(i + 1):
        for index in range(i - h + 1):
            # derivative sqrt(b)/ (2 sqrt(a c)(1-a))
            coef = Q(
                comb(i, h) * comb(i - h, index) * (-1) ** (h + index), 2 * (k + h + 1)
            )
            A = 1
            Bp = 2 * (j + index) + 3
            C = 2 * (k + h) + 3
            ans += coef * B(Bp, C) * B(Bp + C - 2, A)
    return ans


@cache
def alpha_triple(m, i, j, k):
    vals = (i, j, k + 1)
    x, y, z = (vals[(m + t) % 3] for t in [1, 2, 0])
    total = Q(factorial(x) * factorial(y) * factorial(z), factorial(x + y + z + 2))
    count = angle(x, y, z)
    assert angle(x, y, z) + angle(y, z, x) + angle(z, x, y) == total / 2
    return (total / 2 - count) / 2


@cache
def triples(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


@cache
def beta(u, v):
    return Q(factorial(u) * factorial(v), factorial(u + v + 1))


@cache
def simplex(i, j, k):
    return Q(factorial(i) * factorial(j) * factorial(k), factorial(i + j + k + 2))


def cubic(n, x, y):
    x1, x2, x3 = x
    y1, y2, y3 = y
    res = Q()
    for t, h, j in triples(n):
        denom = prod(factorial(2 * index + 1) for index in (t, h, j)) * 4**n
        for k, index in product(range(x1 + 1), range(y2 + 1)):
            c = Q(comb(x1, k) * comb(y2, index), denom)
            c *= simplex(
                2 * h + 1 + y1 + k, 2 * j + 1 + x2 + index, 2 * t + 2 + x3 + y3
            )
            c *= beta(2 * (t + j) + 3 + x2 + x3 + k, x1 - k) * beta(
                2 * (t + h) + 3 + y1 + y3 + index, y2 - index
            )
            res += c
    return res / prod(factorial(i) for i in x + y)


def check(ordered):
    count = 0
    for d in range(5, 10):
        for e in range(d, 11):
            want = Counter()
            for (n, eta, word), v in ordered((d, 0), (0, e)).items():
                if eta == 2:
                    assert len(word) == 3
                    want[n, tuple(sorted(word))] += v
            actual = Counter()
            for n in range((d - 5) // 2 + 1):
                for x, y in product(triples(d - 5 - 2 * n), triples(e - 5 - 2 * n)):
                    actual[n, tuple(sorted(zip(x, y)))] += (
                        cubic(n, x, y) * factorial(d) * factorial(e)
                    )
            assert want == actual, (d, e, want, actual)
            count += len(want)
    print("cubic words", count)
    print(
        "central cubic words",
        *(cubic(n, (0,) * 3, (0,) * 3) * factorial(5 + 2 * n) ** 2 for n in range(3)),
    )


R = fmpz_mpoly_ctx.get(("a", "b", "c", "u", "v", "r"))


def convert(expr):
    return R.from_dict(
        {k: int(x) for k, x in sp.Poly(sp.expand(expr), a, b, c, u, v, r).terms()}
    )


def products(vals, top):
    """Five Moyal factors at unit area. Restore 1/(4^n (2n+5)!) at the end."""
    assert len(vals) == 5
    vals = sorted([convert(x) for x in vals], key=len, reverse=True)
    f = [R.constant(1)] + [R.constant(0)] * top
    for s, x in enumerate(vals, start=1):
        x2 = x * x
        out = []
        for n in range(top + 1):
            t = R.constant(0)
            for i in range(n, -1, -1):
                t = t * x2 + comb(2 * n + s, 2 * i + 1) * f[n - i]
            out.append(t * x)
        f = out
    return f


def integ(poly, shape, m):
    """Integrate resistance tails, then conductance moments."""
    bucket = {}
    for (i, j, k, index, h, t), coef in poly.terms():
        if shape == (1, 3, 2):
            d = (h + 1) * (index + h + 2) * (t + 1)
        else:
            d = (index + 1) * (h + 1) * (t + 1)
        key = (int(i), int(j), int(k))
        bucket[key] = bucket.get(key, 0) + fmpq(coef, d)
    res = 0
    for key, coef in bucket.items():
        frac = alpha_pair(shape, *key) if m < 0 else alpha_triple(m, *key)
        res += fmpq(frac.numerator, frac.denominator) * coef
    return Q(int(res.numerator), int(res.denominator))


def calc(shape, perm, top):
    """Extract the symmetric length-one terms, including the nested brackets."""
    triple = sum(shape) == 5
    ori, F, probe = integrand(triple, shape, perm)
    out = [Q() for _ in range(top + 1)]
    if triple:
        m = perm.index(1)
        assert sp.expand(ori + a * b * c * u * v) == 0
        for x, y, z in (probe, probe[::-1]):
            d1 = sp.expand(det(y, z))
            d2 = sp.expand(det(x, add(y, z)))
            for n, poly in enumerate(products(F + [d1, d2], top)):
                out[n] += integ(poly * convert(-u * v), shape, m) / 6
    else:
        m = -1
        x, y = probe
        d1 = sp.expand(det(y, x))
        factor = sp.cancel(ori / (a * b * c**2 * (a + b + c)))
        for n, poly in enumerate(products(F + [d1], top)):
            out[n] += integ(poly * convert(factor), shape, m) / 2
    return [term / (4**n * factorial(2 * n + 5)) for n, term in enumerate(out)]


def orientations():
    chain = signs(((1, 6, 2), (3, 7, 4)), (0, 5))
    assert chain == {key: -sign(key) for key in permutations(range(3))}
    for shape in ((1, 3, 2), (2, 2, 2), (2, 2, 1)):
        triple = sum(shape) == 5
        for perm in permutations(range(3 if triple else 2)):
            if shape == (2, 2, 2) and perm == (1, 0):
                continue
            ori, F, P = integrand(triple, shape, perm)
            if triple:
                assert ori == -a * b * c * u * v
                assert not sp.expand(F[0].subs(c, 1 - a - b) - (1 - a - b) * u * v)
                assert F[1:] == [-a * v, b * u]
                expect = [
                    (1 - (1 - a) * u, a * v),
                    (b * u, 1 - (1 - b) * v),
                    (c * u, c * v),
                ]
                for k, x in enumerate(expect):
                    assert all(not sp.expand(i - j) for i, j in zip(x, P[perm[k]]))
            else:
                d = 1 if shape == (1, 3, 2) and perm == (0, 1) else -1
                assert not sp.expand(ori - d * a * b * c**2 * (u - v) * (a + b + c))
    print("later-left signs: chain, 3 squares, 6 ordered trees, zero time covariance")


def main(top):
    orientations()
    check(YANGIAN["ordered"])
    first = calc((1, 3, 2), (0, 1), top)
    second = calc((2, 2, 2), (0, 1), top)
    branch = calc((2, 2, 1), (0, 1, 2), top)
    center = calc((2, 2, 1), (0, 2, 1), top)
    # The reflection and p,q exchange reduce nine tests to four integrals.
    assert calc((1, 3, 2), (1, 0), 1) == first[:2]
    for perm in permutations(range(3)):
        ref = center if perm[2] == 1 else branch
        assert calc((2, 2, 1), perm, 1) == ref[:2]
    print("n, 132, 222, 221-long, 221-short")
    for n in range(top + 1):
        print(n, first[n], second[n], branch[n], center[n])
    predicted = {}
    moments = [Q(), Q()]
    print("n, PBW, two probes, three probes, effective shift, b_(3+n)")
    for n in range(top + 1):
        d = 7 + 2 * n
        value = YANGIAN["symmetric"]((d, 0), (0, d))
        sym = Q(value[(n, 2, ((0, 0),))], factorial(d) ** 2)
        pair = 2 * first[n] + second[n]
        triple = 4 * branch[n] + 2 * center[n]
        moments.append(4**n * factorial(2 * n + 8) * (pair - triple))
        shift = (moments[-1] - 2 * moments[-2] + moments[-3]) / (
            4**n * factorial(2 * n + 4)
        )
        if n < 2:
            assert shift == (Q(1, 3432), Q(2089, 399072960))[n]
        predicted[3 + n] = -1536 * 24**n * (sym + pair - triple)
        print(n, sym, pair, triple, shift, predicted[3 + n], flush=True)
    bulk = {
        int(line.split()[0]): Q(line.split()[-1])
        for line in (HERE / "reduced.log").read_text().splitlines()
        if len(line.split()) == 3
    }
    # Independent ninth-order soft replay, including the linear-in-V projection.
    assert predicted[9] == Q(-4243004405093089, 111986911562017716583734375)
    assert predicted == {k: bulk[k] for k in range(3, top + 4)}
    print("bulk comparison passed through k=9")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main(6)
