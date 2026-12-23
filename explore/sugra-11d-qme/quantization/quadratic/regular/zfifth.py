"""Build the ordinary seven-ghost test for the first positive radial level."""

import subprocess
import sys
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt, lcm
from pathlib import Path

# Letters carry two ordinary Taylor indices. T is the omitted torus letter.
A, D, Y = 4096, 8192, 12288
T = A + 64
f = Y + 1


def letter(t, i, j):
    return t + 64 * i + j


def decomp(g):
    return g // 4096 * 4096, (g % 4096) // 64, g % 64


@cache
def ext(t, count, vmax, wmax, first):
    if count == 0:
        return [((), 0, 0)]
    result = []
    for cost in range(first // 64, vmax + 2 * wmax + 1):
        for j in range(min(wmax, cost // 2), -1, -1):
            i = cost - 2 * j
            index = cost * 64 + 32 - j
            g = letter(t, i, j)
            if index < first or i > vmax or g == T:
                continue
            for w, u, v in ext(t, count - 1, vmax - i, wmax - j, index + 1):
                result.append(((g,) + w, u + i, v + j))
    return result


@cache
def even(length, v, w, first):
    if not length:
        return [()] if not v and not w else []
    if w < length:
        return []
    result = []
    for i in range(v + 1):
        for j in range(1, w - length + 2):
            g = letter(Y, i, j)
            if g < first:
                continue
            for h in even(length - 1, v - i, w - j, g):
                result.append((g,) + h)
    return result


def generate(n, polar):
    """Equation (9) of pairs.md with r=m-1 written as m in the loops."""
    for m in range(3):
        for b in range(n + 1):
            v = n - 1 - b - 2 * m
            w = 8 + b + 2 * m
            if v < 0 or (not polar and v > 3):
                continue
            M = 3 - m
            upper = M + ((n + 6) // 2 if polar else 6 + m)
            for aa, va, ja in ext(A, n - b, v, upper, 0):
                for dd, vd, jd in ext(D, b, v - va, upper - ja, 0):
                    L = ja + jd - M
                    extword = tuple(sorted(aa + dd))
                    if polar:
                        for p in range(max(1, -L), v - va - vd + w - 2 * L + 1):
                            for h in even(L + p, v - va - vd, w + p, f + 1):
                                yield m, p, extword + h
                    elif L >= 0:
                        for h in even(L, v - va - vd, w, f):
                            yield m, extword + h


# Scalar variation from the two spatial recursions of rotation.md.
@cache
def spatial(n, t, k, p, s):
    if s == 0:
        if n == 0 and t == A and k > 0:
            return {(letter(A, p, k - 1),): F(1, k)}
        if n == 0 and t == D:
            return {(letter(D, p, k),): F(-1)}
        return {}
    out = Counter()
    i = s - (t != Y)
    m = {A: k + 1, D: F(2 * k + 3, 2), Y: 1}[t]
    div = 1 if t == Y else F(1, s)

    def add(c, y, g=None):
        for w, u in y.items():
            term = tuple(sorted(w + (g,))) if g else w
            out[term] += c * u

    for a in range(p + 1):
        for b in range(1, i + 2):
            add(
                m * div * b,
                spatial(n, A if t == A else D, k + (t != Y), p - a, i + 1 - b),
                letter(Y, a, b),
            )
    if t == A and n:
        add(-(p + 1) * div, spatial(n - 1, D, k, p + 1, i))
    if t == D:
        add(-F(p + 1, 2) * div, spatial(n, A, k + 1, p + 1, i))
    if t == Y:
        add(-(p + 1), spatial(n, A, 0, p + 1, i))
    return {w: c for w, c in out.items() if c}


def generator(g, n):
    """Terms multiplying the nth power of the squared rotation curvature."""
    t, p, s = decomp(g)
    if t == Y:
        for w, c in spatial(n, Y, 0, p, s).items():
            if w[0] != T:
                yield w, c
        return
    if n == 0:
        for i in range(p + 2):
            for j in range(s + 1):
                a = letter(A, i, j)
                b = letter(t, p + 1 - i, s - j)
                if a >= b or T in (a, b):
                    continue
                c = (
                    (s + 1) * (F(i, j + 1) - F(p + 1 - i, s - j + 1))
                    if t == A
                    else F(i * (2 * (s - j) + 1), 2 * j + 2) - (p + 1 - i)
                )
                if c:
                    yield (a, b), c
        for i in range(p + 1):
            for j in range(p + 1 - i):
                a = letter(D, i, 0)
                b = letter(t, p - i - j, s + 1)
                y = letter(Y, j, 1)
                c = -(s + 1) if t == A else -F(2 * s + 3, 2)
                yield (a, b, y), c
    if n == 1 and t == A:
        for i in range(p + 2):
            for j in range(s + 2):
                a = letter(D, i, j)
                b = letter(D, p + 1 - i, s + 1 - j)
                if a >= b:
                    continue
                c = (s + 1) * (i * (2 * (s + 1 - j) + 1) - (p + 1 - i) * (2 * j + 1))
                if c:
                    yield (a, b), c


@cache
def coeff(g, n):
    return tuple(
        (w, c)
        for w, c in generator(g, n)
        if sum((x % 4096) // 64 for x in w) <= 3 and sum(1 for x in w if x >= Y) <= 8
    )


def rational(word, ids):
    m, w = word
    out = Counter()
    for k, g in enumerate(w):
        ext = g < Y
        if not ext and k and w[k - 1] == g:
            continue
        c0 = 1 - 2 * (k % 2) if ext else w.count(g)
        rem = w[:k] + w[k + 1 :]
        for n in range(m + 1):
            for inc, c in coeff(g, n):
                if len(inc) + len(rem) > 13 + (m - n):
                    continue
                if inc[0] in rem or (ext and inc[1] in rem):
                    continue
                h = tuple(sorted(rem + inc))
                j = ids.get((m - n, h))
                if j is None:
                    continue
                sign = bisect_left(rem, inc[0])
                if ext:
                    sign += bisect_left(rem, inc[1]) + (inc[1] < inc[0])
                out[j] += (-1 if sign % 2 else 1) * c0 * c
    return {j: c for j, c in out.items() if c}


def rr(v, m):
    b = isqrt(m // 2)
    r, s = m, v
    t, u = 0, 1
    while s > b:
        q, d = divmod(r, s)
        r, s = s, d
        t, u = u, t - u * q
    if abs(u) > b or gcd(s, u) != 1:
        return None
    return F(s, u)


def selected(word):
    m, w = word
    return not m and all(i <= {A: 3, D: 1, Y: 2}[t] for t, i, j in map(decomp, w))


def functional(executable, tmp):
    x = list(generate(6, False))
    y = list(generate(7, False))
    ids = {w: i for i, w in enumerate(y)}
    assert len(x) == 34096 and len(y) == len(ids) == 16576
    mask = [int(not selected(w)) for w in y]
    assert len(y) - sum(mask) == 13710
    print(
        "Ordinary inputs, targets, retained targets", len(x), len(y), len(y) - sum(mask)
    )
    # Choose this value on a nonpivot in the specified sparse elimination.
    word = (
        0,
        (
            A,
            A + 1,
            A + 2,
            A + 3,
            D,
            D + 1,
            D + 2,
            f,
            f + 1,
            f + 2,
            f + 2,
            Y + 65,
            Y + 129,
        ),
    )
    seed = ids[word]
    assert seed == 5735
    matrix = tmp / "matrix"
    digits = tmp / "digits"
    with matrix.open("w", encoding="ascii") as out:
        print(len(x), len(y), seed, file=out)
        print(*mask, file=out)
        for w in x:
            col = rational(w, ids)
            d = lcm(*(c.denominator for c in col.values()))
            print(
                len(col),
                *(item for i in sorted(col) for item in (i, int(col[i] * d))),
                file=out,
            )
    with matrix.open("rb") as inp, digits.open("wb") as out:
        subprocess.run([executable, "solve"], stdin=inp, stdout=out, check=True)
    m = 1
    values = [0] * len(y)
    with digits.open(encoding="ascii") as inp:
        for line in inp:
            row = list(map(int, line.split()))
            assert len(row) == len(y)
            values = [v + m * d for v, d in zip(values, row)]
            m *= prime
    assert m == prime**100
    result = [rr(v, m) for v in values]
    assert result[seed] == 1 and all(
        c is not None and c.denominator % prime for c in result
    )
    assert not any(a * c for a, c in zip(mask, result))
    # The finite-field solve only suggests a test. Check every relation over Q.
    with matrix.open(encoding="ascii") as inp:
        next(inp)
        next(inp)
        count = 0
        for line in inp:
            n, *col = map(int, line.split())
            assert len(col) == 2 * n
            assert not sum(result[i] * c for i, c in zip(col[::2], col[1::2]))
            count += 1
        assert count == len(x)
    print(
        "Rational relations checked, nonzero coefficients",
        count,
        sum(map(bool, result)),
    )
    return result


prime = 251


def mod(c):
    return c.numerator * pow(c.denominator, -1, prime) % prime


@cache
def allcoeff(g, n):
    # Six polar ghosts give L >= 0. For a retained term at seven ghosts
    # L <= 6, so even a form replacement uses at most seven forms.

    return tuple(
        (w, mod(c))
        for w, c in generator(g, n)
        if sum((x % 4096) // 64 for x in w) <= 6 and sum(1 for x in w if x >= Y) <= 12
    )


def column(word, post, rhs):
    m, p, w = word
    out = Counter()
    r = 0
    seq = w + (f,)
    for k, g in enumerate(seq):
        ext = g < Y
        if not ext and k and w[k - 1] == g:
            continue
        c0 = 1 - 2 * (k % 2) if ext else w.count(g) if g != f else -p
        rem = w[:k] + w[k + 1 :]
        p0 = p + (g == f)
        for n in range(m + 1):
            for inc, c in allcoeff(g, n):
                if inc[0] in rem or (ext and inc[1] in rem):
                    continue
                pp = p0 - inc.count(f)
                term = inc if pp == p0 else tuple(a for a in inc if a != f)
                h = tuple(sorted(rem + term + (f,) * (-pp)))
                key = (m - n, pp, h)
                if pp > 0 and key not in post:
                    continue
                if pp <= 0 and (m - n, h) not in rhs:
                    continue
                sign = bisect_left(rem, inc[0])
                if ext:
                    sign += bisect_left(rem, inc[1]) + (inc[1] < inc[0])
                v = (-1 if sign % 2 else 1) * c0 * c
                if pp > 0:
                    out[key] += v
                else:
                    r += v * rhs[m - n, h]
    return {i: c % prime for i, c in out.items() if c % prime}, r % prime


def pivot(k):
    m, p, w = k
    if A not in w:
        return (m, p + 1, tuple(sorted(w + (A, Y + 65))))
    if D not in w and Y + 65 not in w:
        return (m, p + 1, tuple(sorted(w + (D, Y + 2))))


def normalized(k):
    _, p, w = k
    if A not in w:
        return None
    if D in w:
        if p > 1 and (Y + 65 in w or Y + 2 in w):
            return None
        sign = (-1) ** (w.index(D) - 1)
        return (p, tuple(g for g in w if g not in (A, D)), sign)
    if p != 1 or Y + 65 not in w:
        return None
    r = list(w)
    r.remove(A)
    r.remove(Y + 65)
    return 0, tuple(r), 1


def pullback(values, path):
    """Add outgoing rows to annihilate both sets of discarded inputs."""
    rhs = {w: mod(c) for w, c in zip(generate(7, False), values) if c}
    inputs = list(generate(6, True))
    post = set(generate(7, True))
    data = {}
    targets = {}
    for k in inputs:
        data[k] = column(k, post, rhs)
        if p := pivot(k):
            assert p in data[k][0] and p not in targets
            targets[p] = k

    def value(k):
        col, r = data[k]
        return (r + sum(v * solve(j) for j, v in col.items())) % prime

    @cache
    def solve(j):
        if j not in targets:
            return 0
        k = targets[j]
        col, r = data[k]
        v = r + sum(c * solve(i) for i, c in col.items() if i != j)
        return -v * pow(col[j], -1, prime) % prime

    for k in targets.values():
        assert not value(k)
    words = []
    total = 0
    for k in inputs:
        if (w := normalized(k)) is not None:
            total += 1
            p, h, s = w
            c = s * value(k) % prime
            if c:
                words.append((c, p, len(h), *h))
    print(
        "Polar words, omitted inputs, normalized words, entries modulo 251",
        len(inputs),
        len(targets),
        total,
        len(words),
    )
    with path.open("w", encoding="ascii") as out:
        for w in words:
            print(*w, file=out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    directory = Path(sys.argv[2])
    pullback(functional(sys.argv[1], directory), directory / "row")
