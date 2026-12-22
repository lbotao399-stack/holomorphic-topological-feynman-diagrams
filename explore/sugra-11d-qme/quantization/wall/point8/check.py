"""Point transport on five vector jets and the 23-letter scalar support."""

import sys
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from shear8 import scalar
from straighten import partitions


def maps():
    n = 5
    groups = set()
    for f in product(*(tuple(j for j in range(n) if j != i) for i in range(n))):
        if f in groups:
            continue
        orbit = set()
        for h in permutations(range(n)):
            g = [0] * n
            for i, j in enumerate(f):
                g[h[i]] = h[j]
            orbit.add(tuple(g))
        groups.update(orbit)
        yield sorted(orbit)


orbits = list(maps())


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return [a + b for a, b in zip(x, y)]


def mul(c, x):
    return [a * c for a in x]


def bracket(X, Y):
    p, u = X
    q, v = Y
    a = dot(q, u)
    b = dot(p, v)
    return [(add(p, q), add(mul(a, v), mul(-b, u))), (q, mul(-a, v)), (p, mul(b, u))]


def evaluate(T):
    P, U = zip(*T)
    d = int(fmpz_mat(P).det()) ** 5
    A = [[dot(u, q) for q in P] for u in U]
    assert all(not A[i][i] for i in range(5))
    return [
        d * sum(prod(A[i][j] for i, j in enumerate(f)) for f in orb) for orb in orbits
    ]


def ce(T):
    row = [0] * len(orbits)
    for i, j in combinations(range(6), 2):
        rest = [v for h, v in enumerate(T) if h not in (i, j)]

        for X in bracket(T[i], T[j]):
            row = add(row, mul((-1) ** (i + j), evaluate([X] + rest)))
    return row


def rows():
    # Integer evaluation points, defined by a fixed recurrence.
    seed = 20261222

    def entry(limit):
        nonlocal seed
        seed = (seed * 16807) % 2147483647
        return seed % (2 * limit + 1) - limit

    for _ in range(18):
        x = [
            (
                [int(i == j) for j in range(5)],
                [entry(4) if j != i else 0 for j in range(5)],
            )
            for i in range(5)
        ]
        p = [entry(3) for _ in range(4)] + [1]
        u = [entry(4) for _ in range(4)]
        u.append(-dot(u, p))
        assert not dot(p, u)
        yield ce(x + [(p, u)])


if __name__ == "__main__":
    assert len(orbits) == 13 and sum(map(len, orbits)) == 4**5
    print("orbits", len(orbits))
    for orbit in orbits:
        print("".join(map(str, orbit[0])), len(orbit))
    A = fmpz_mat(list(rows()))
    rank = A.rank()
    print("integer CE matrix, rows columns rank", A.nrows(), A.ncols(), rank)
    assert (A.nrows(), A.ncols(), rank) == (18, 13, 13)
    s = [t for t in partitions(23) if scalar(t)]
    support = (len(s), min(t[0] for t in s))
    print("scalar q=23, types and minimum first row", *support)
    assert support == (125, 9)
