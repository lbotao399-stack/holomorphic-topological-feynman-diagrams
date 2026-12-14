"""Strict six-point integration by parts and independent exact elimination."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from operator import itemgetter
from flint import fmpq as Q

V = range(6)
EDGES = ((0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)) + tuple(
    (i, j) for j in (4, 5) for i in range(j)
)
E = {f: i for i, e in enumerate(EDGES) for f in (e, e[::-1])}
TRIS = tuple(tuple(E[i] for i in combinations(a, 2)) for a in combinations(V, 3))
MOVES = tuple(permutations(V, 3))
GROUP = tuple(
    tuple(E[g[i], g[j]] for i, j in EDGES)
    for g in (
        tuple((s * i + k) % 4 for i in range(4)) + (4 ^ j, 5 ^ j)
        for s in (1, 3)
        for k in range(4)
        for j in (0, 1)
    )
)
ACT = tuple(itemgetter(*g) for g in GROUP)
INC = tuple(itemgetter(*(j for j, e in enumerate(EDGES) if v in e)) for v in V)
ZERO = Q(0)


def canonical(p):
    return min(f(p) for f in ACT)


def check(p):
    assert len(p) == 15 and max(p) < 13
    assert all(p[i] + p[j] + p[k] < 26 for i, j, k in TRIS)
    assert all(sum(f(p)) == 26 for f in INC)
    assert all(x % 2 == (i < 4) for i, x in enumerate(p))


def identity(p, x, y, j):
    check(p)
    yield p, p[E[x, j]] - p[E[x, y]]
    for i in V:
        if i in (x, y, j) or p[E[x, i]] == 0:
            continue
        for a, b, s in ((j, y, 1), (y, j, -1)):
            q = list(p)
            q[E[x, i]] += 2
            q[E[y, j]] += 2
            q[E[x, a]] -= 2
            q[E[i, b]] -= 2
            check(q)
            yield tuple(q), s * p[E[x, i]]


def equations(path):
    """Each tag is a list of 15 exponents and the ordered differentiation triple."""
    for text in Path(path).read_text().splitlines():
        if len(text) == 17:
            p = tuple(int(x, 16) - 3 for x in text[:15])
            triple = MOVES[int(text[15:], 16)]
        else:
            assert len(text) == 18
            p = tuple(int(x, 18) - 5 for x in text[:15])
            triple = tuple(map(int, text[15:]))
            assert triple in MOVES
        row = Counter()
        for a, c in identity(p, *triple):
            if c:
                row[canonical(a)] += c
        yield {a: c for a, c in row.items() if c}


def priority(p):
    return (p[4] + p[5] + p[14], p[14], max(p[4], p[5]), sum(x * x for x in p), p)


def subtract(r, c, b):
    for j, v in b.items():
        t = r.get(j, ZERO) - c * v
        if t:
            r[j] = t
        else:
            r.pop(j, None)


def solve(path, exterior, key=priority):
    """The exterior callback on canonical tuples returns None on unknowns.
    Otherwise it returns ten exact positions, pi^(-3/2) removed.
    The tag list supplies equations only. Rank and solutions are over Q.
    """
    pivots = {}
    names = {}
    boundary = {}

    @lru_cache(None)
    def locate(p):
        values = exterior(p)
        if values is None:
            assert key(p)[0] >= 0 and key(p) not in names
            names[key(p)] = p
            return key(p)
        assert len(values) == 10
        boundary[p] = {(-j - 1,): Q(v) for j, v in enumerate(values) if v}
        return None

    for row in equations(path):
        r = {}
        for p, c in row.items():
            i = locate(p)
            if i is None:
                subtract(r, -c, boundary[p])
            else:
                r[i] = Q(c)
        while True:
            i = max(r)
            assert i in names
            c = r.pop(i)
            if i not in pivots:
                pivots[i] = {j: v / c for j, v in r.items()}
                break
            subtract(r, c, pivots[i])
    assert pivots.keys() == names.keys()
    locate.cache_clear()
    boundary.clear()
    values = {}
    for i in sorted(names):
        r = [ZERO] * 10
        for j, c in pivots.pop(i).items():
            if j[0] < 0:
                r[-j[0] - 1] -= c
            else:
                for k, v in enumerate(values[names[j]]):
                    if v:
                        r[k] -= c * v
        values[names[i]] = tuple(r)
    return values
