"""Homogeneous ideal of inserted shares over Q, graded by word length."""

from functools import lru_cache
from math import gcd, comb
from heapq import heappush, heappop
from itertools import product
from generator import mons

# One byte per exponent, most significant variable last.
# Each exponent is below 128, so a negative byte in v-u detects failure.
mask = 0x8080808080


def key(a):
    return sum(i << (8 * j) for j, i in enumerate(a))


def unpack(m):
    return tuple((m >> (8 * j)) & 255 for j in range(5))


def divides(u, v):
    return not ((v - u) & mask)


def normalize(a):
    if not a:
        return {}
    g = gcd(*a.values())
    if a[min(a)] < 0:
        g = -g
    if g == 1:
        return a
    return {i: c // g for i, c in a.items()}


def combine(f, a, g, b, q):
    """a f + b x^q g."""
    if a != 1:
        f = {u: a * v for u, v in f.items()}
    for u, v in g.items():
        k = q + u
        r = f.get(k, 0) + b * v
        if r:
            f[k] = r
        elif k in f:
            del f[k]
    return f


def groebner(rows):
    """Buchberger with minimal colon generators, exact integer reductions."""
    polynomials = []
    leading = []
    coords = []
    divisors = []
    todo = []
    reducer = {}

    def add(f):
        j = len(polynomials)
        l = min(f)
        assert all(not divides(u, l) for u in leading)
        ex = unpack(l)
        others = []
        for i, r in enumerate(coords):
            # Minimal monomial generators of the colon ideal.
            q = tuple(max(0, a - b) for a, b in zip(r, ex))
            others.append((sum(q), key(q), i))
        chosen = []
        for n, q, i in sorted(others):
            if any(divides(v, q) for v in chosen):
                continue
            chosen.append(q)
            if q == leading[i] or (len(f) == 1 and len(polynomials[i]) == 1):
                continue
            heappush(todo, (sum(ex) + n, q + l, i, j))
        polynomials.append(f)
        leading.append(l)
        coords.append(ex)
        divisors.append(j)
        reducer.clear()

    for row in rows:
        add({key(mons[i]): a for i, a in row})
    count = 0
    while todo:
        degree, m, i, j = heappop(todo)
        assert degree < 128
        count += 1
        vi, vj = leading[i], leading[j]
        u, v = polynomials[i], polynomials[j]
        h = combine({}, 1, u, v[vj], m - vi)
        h = combine(h, 1, v, -u[vi], m - vj)
        while h:
            t = min(h)
            if t not in reducer:
                reducer[t] = next((k for k in divisors if divides(leading[k], t)), None)
            k = reducer[t]
            if k is None:
                break
            a = leading[k]
            b = polynomials[k]
            g = gcd(b[a], h[t])
            h = combine(h, b[a] // g, b, -h[t] // g, t - a)
        # An irreducible leading term suffices, even if the tail is reducible.
        if h:
            add(normalize(h))
    return coords, count


@lru_cache(maxsize=2048)
def numerator(gens):
    # Slice the monomial ideal by the exponent in the last variable.
    if not gens:
        return ()
    if not any(gens[0]):
        return (1,)
    layers = {}
    for u in gens:
        layers.setdefault(u[-1], set()).add(u[:-1])
    acc = []
    terms = set()
    prev = ()
    for k, row in sorted(layers.items()):
        terms.update(row)
        nxt = numerator(tuple(sorted(terms)))
        if len(acc) < k + max(len(prev), len(nxt)):
            acc += [0] * (k + max(len(prev), len(nxt)) - len(acc))
        for i, v in enumerate(nxt):
            acc[k + i] += v
        for i, v in enumerate(prev):
            acc[k + i] -= v
        prev = nxt
    while acc and not acc[-1]:
        acc.pop()
    return tuple(acc)


def dimension(num, n):
    return sum(c * comb(n + 4 - i, 4) for i, c in enumerate(num) if i <= n)


def socle(gens):
    """Standard monomials of degree >=11 killed by all five variables."""
    maxes = [max(r) for r in zip(*gens)]
    p = {key(g) for g in gens}
    units = [1 << (8 * j) for j in range(5)]
    for m in product(*[range(x + 1) for x in maxes]):
        if sum(m) < 11:
            continue
        u = key(m)
        if any(j > 0 and u - t in p for j, t in zip(m, units)):
            p.add(u)
    return [
        m
        for m in product(*[range(x) for x in maxes])
        if sum(m) >= 11 and key(m) not in p and all(key(m) + t in p for t in units)
    ]


def solve(rows):
    leads, pairs = groebner(rows)
    num = numerator(tuple(sorted(leads)))
    numerator.cache_clear()
    assert not any(num[:11]) and num[11] == len(rows)
    return dict(
        d=len(rows),
        pairs=pairs,
        initial=len(leads),
        max_degree=max(map(sum, leads)),
        num=num[11:],
        socle=socle(leads),
    )
