"""Exact first-jet lattice and its cycle filtration. See lattice.md."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, factorial

# Each word is 32 * kind + the bitmask of its exterior spatial indices.
# Types 0..10 are the active singleton, open doubleton, three triples,
# open quadruple, three quintuples and the two *constant* currents.
lengths = (1, 2, 3, 3, 3, 4, 5, 5, 5, 2, 4)


def kind(a):
    return a // 32


def mask(a):
    return a % 32


def odd(a):
    return mask(a).bit_count() % 2


@cache
def opts(i):
    return tuple(
        sorted(
            i * 32 + sum(1 << j for j in x) for x in combinations(range(5), lengths[i])
        )
    )


@cache
def insert(x, w):
    s = 1
    for i, t in enumerate(w):
        if x <= t:
            if t == x and odd(x):
                return (), 0
            return w[:i] + (x,) + w[i:], s
        if odd(x) and odd(t):
            s = -s
    return w + (x,), s


def add(t, k, v):
    v = t.get(k, 0) + v
    if v:
        t[k] = v
    else:
        t.pop(k, None)


def ax(t, w, h=1):
    for k, c in w.items():
        add(t, k, h * c)


def inv(x):
    return Fraction(1, x)


def kernel(V):
    """Dependencies of the raising columns, normalized on the free coordinates."""
    piv = {}
    for i, v in enumerate(V):
        t = {i: 1}
        while v:
            j = min(v)
            if j not in piv:
                y = inv(v[j])
                piv[j] = (
                    {k: x * y for k, x in v.items()},
                    {k: x * y for k, x in t.items()},
                )
                break
            c = -v[j]
            w, u = piv[j]
            ax(v, w, c)
            ax(t, u, c)
        else:
            yield i, t


def rank(cols):
    """Column rank over the rationals. Consumes its arguments."""
    piv = {}
    for v in cols:
        while v:
            j = min(v)
            if j not in piv:
                h = inv(v[j])
                piv[j] = {k: c * h for k, c in v.items()}
                break
            ax(v, piv[j], -v[j])
    return len(piv)


@cache
def blocks(q, start):
    if q == 0:
        return ((),)
    return tuple(
        (a,) + b
        for a in range(start, len(lengths))
        if lengths[a] <= q
        for b in blocks(q - lengths[a], a)
    )


@cache
def minus(w, m):
    t = tuple(x - ((m >> i) & 1) for i, x in enumerate(w))
    return t if min(t) >= 0 else ()


def monos(w, L, b=0):
    if not L:
        yield ()
        return
    a = L[0]
    for x in opts(a):
        if x < b:
            continue
        z = minus(w, mask(x))
        if not z or max(z) >= len(L):
            continue
        for m in monos(z, L[1:], x + odd(x)):
            yield (x,) + m


def raise_col(v):
    out = {}
    for k, x in enumerate(v):
        for i in range(4):
            if (mask(x) >> i) & 3 == 2:
                w, c = insert(x - (1 << i), v[:k] + v[k + 1 :])
                if c:
                    add(out, (i, w), (-1) ** (odd(x) * sum(odd(r) for r in v[:k])) * c)
    return out


def bases(mu):
    """Highest multiplicity spaces with all graded word symmetries."""
    B = {}
    for b in blocks(sum(mu), 0):
        if b.count(0) > 5 or len(b) < mu[0]:
            continue
        vv = list(monos(mu, b))
        for j, F in kernel(raise_col(v) for v in vv):
            B[vv[j]] = {vv[k]: c for k, c in F.items()}
    return B


@cache
def pair(a, b, i=0):
    """Nonzero joins, with unit colour coefficient and exterior sign."""
    m = mask(a)
    n = mask(b)
    if m & n:
        return 0, 0
    u = kind(a)
    v = kind(b)
    if v >= 9 or u >= 9:
        return 0, 0
    if u == 0:
        if v == 0:
            g = 1
        elif v == 1:
            g = 2 + i
        elif v == 2 + i:
            g = 5
        elif v == 5:
            g = 6 + i
        else:
            return 0, 0
    elif u == 1:
        if v == 1:
            g = 5
        elif 2 <= v <= 4:
            g = v + 4
        else:
            return 0, 0
    else:
        return 0, 0
    sign = (-1) ** sum(
        (m >> j & 1) * (n & ((1 << j) - 1)).bit_count() for j in range(5)
    )
    return g * 32 + m + n, sign


def merge(w, j, k, i=0):
    a, b = w[j], w[k]
    g, c = pair(a, b, i)
    if not c:
        return (), 0
    c *= (-1) ** (
        odd(a) * sum(odd(t) for t in w[:j])
        + odd(b) * sum(odd(t) for t in w[:j] + w[j + 1 : k])
    )
    v, d = insert(g, w[:j] + w[j + 1 : k] + w[k + 1 :])
    return v, c * d


@cache
def project(w, i):
    """Eliminate one active singleton at a time. Omit (2t)^(-1) per join."""
    if not w or kind(w[0]):
        return {w: 1}
    t = {}
    for k in range(1, len(w)):
        v, c = merge(w, 0, k, i)
        if c:
            ax(t, project(v, i), c)
    return t


@cache
def cap(w):
    """The Borel lowering. A closure is the only source of a new cycle."""
    t = {}
    for j, x in enumerate(w):
        if kind(x) in (1, 5):
            y = (9 if kind(x) == 1 else 10) * 32 + mask(x)
            v, c = insert(y, w[:j] + w[j + 1 :])
            if c:
                add(t, v, c)
        for k in range(j + 1, len(w)):
            v, c = merge(w, j, k)
            if c:
                add(t, v, c)
    return t


def pt(v, f):
    out = {}
    for w, c in v.items():
        ax(out, f(w), c)
    return out


def cnum(w):
    return sum(kind(x) >= 9 for x in w)


def pnum(w):
    return len(w) - cnum(w)


def open_projection(V, piv):
    """Reconstruct in the highest-vector basis, verifying all components."""
    D = {}
    for w, c in V.items():
        if w in piv:
            D[w] = c
    T = {}
    for w, c in D.items():
        ax(T, piv[w], c)
    assert V == T
    return D


@cache
def binvec(i, d, m):
    """Taylor coefficient for the roots on axis i, split over Q."""
    out = []
    for j in range(d + 1):
        if i == 2:
            # Roots (1,0) and (0,1), paired with the opposite axis.
            out.append((int(j == m) * (-1) ** m, int(j == d - m)))
            continue
        v = sum(
            (-1) ** k * comb(m, k) * comb(d - m, j - k)
            for k in range(max(0, j - d + m), min(m, j) + 1)
        )
        a = Fraction(v, 2**m)
        if i == 0:
            # Roots (1,1) and (1,-1).
            out.append((a, (-1) ** ((j - m) % 2) * a))
        else:
            # Real and imaginary parts for the two conjugate roots.
            b = a * (-1) ** (((j - m) % 4) // 2)
            out.append((0, b) if (j - m) % 2 else (b, 0))
    return out


def mats(mu):
    """Polar coefficients in the dual bundle-section basis.

    On a source with singleton columns, i fixes the surviving axis. After
    eliminating its singletons, j counts extra applications of the lowering.
    The total drop in open-path count then fixes the initial pole order k.
    Row b is the coefficient of t^(-b) at one of the two roots.
    """
    B = bases(mu)
    A = {w: v for w, v in B.items() if not w or kind(w[0])}
    id0 = {}
    p = 0
    for u in A:
        id0[u] = p
        p += 17 - 2 * pnum(u)
    for v, F in B.items():
        if v in A:
            continue
        c = cnum(v)
        for i in range(3):
            T = pt(F, lambda w, i=i: project(w, i))
            if not T:
                continue
            rows = defaultdict(dict)
            j = 0
            while T:
                R = open_projection(T, A)
                for u, n in R.items():
                    a = pnum(u)
                    d = 16 - 2 * a
                    k = pnum(v) - pnum(u) - j
                    assert 0 < k <= 5
                    for b in range(1, k + 1):
                        co = n * Fraction(comb(d - j, k - b), 2**k * factorial(j))
                        for h, pair0 in enumerate(binvec(i, d, j + k - b)):
                            for side, t in enumerate(pair0):
                                if t:
                                    add(rows[side, b], id0[u] + h, co * t)
                T = pt(T, cap)
                j += 1
            for r in rows.values():
                if r:
                    yield c, r, id0, p
    yield -1, {}, id0, p


def analyze(mu):
    rows = []
    assoc = defaultdict(list)
    for c, r, ids, p in mats(mu):
        if c == -1:
            break
        rows.append(r)
        assoc[c].append(r)
    vector = {
        j: cnum(u) for u, h in ids.items() for j in range(h, h + 17 - 2 * pnum(u))
    }
    filt = {
        c: rank({j: v for j, v in r.items() if vector[j] == c} for r in x)
        for c, x in assoc.items()
    }
    assert all(all(vector[j] >= c for j in r) for c, x in assoc.items() for r in x)
    R = rank(rows)
    assert R == sum(filt.values())
    if ids:
        print(
            "weight",
            mu,
            "words",
            len(ids),
            "section columns",
            p,
            "rank",
            R,
            "graded ranks",
            sorted(filt.items()),
        )
    return len(ids), p, R


if __name__ == "__main__":
    assert __debug__
    for q in (0, 2, 4, 6, 8, 10):
        sums = [0, 0, 0]
        for w in combinations(range(q + 5), 5):
            mu = tuple(reversed([v - j for j, v in enumerate(w)]))
            if sum(mu) == q and mu[0] <= q // 2 and (q < 10 or mu[0] >= 5):
                sums = [u + v for u, v in zip(sums, analyze(mu))]
        print("degree", q, "totals", tuple(sums))
