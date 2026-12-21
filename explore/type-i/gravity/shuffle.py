"""Unrestricted invariant quintics on diagonal gauge colours. Exact coefficient elimination."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

import sympy as sp

SIX = tuple(range(6))


def orbits(k):
    """Each vector contracts a momentum on a different slot of the same quintic."""
    remaining = set(product(*[tuple(j for j in range(4) if j != i) for i in range(k)]))
    while remaining:
        w = min(remaining)
        orbit = set()
        for a, b in product(permutations(range(k)), permutations(range(k, 4))):
            u = [None] * k
            for i, j in enumerate(w):
                u[a[i]] = (a + b)[j]
            orbit.add(tuple(u))
        remaining.difference_update(orbit)
        yield tuple(sorted(orbit))


def lift(orbit, gravity):
    """Insert the mu^3 current or the mu AA current. Eliminate a[i,5] or a[5,4]."""
    r = len(orbit[0])
    k = r + 2 * int(gravity)
    raw = Counter()
    group = range(k) if gravity else range(k, 6)
    for i, j in combinations(group, 2):
        rest = [s for s in SIX if s not in (i, j)]
        for w in orbit:
            factors = [None] * k
            if gravity:
                factors[i] = j
                factors[j] = i
            for pos, target in enumerate(w):
                factors[rest[pos]] = rest[target]
            raw[tuple(factors)] += 1
    out = Counter()
    for targets, c in raw.items():
        choices = []
        for i, j in enumerate(targets):
            assert i != j
            omit = 5 if i != 5 else 4
            if j == omit:
                c *= -1
                choices.append([s for s in SIX if s not in (i, omit)])
            else:
                choices.append([j])
        for w in product(*choices):
            out[w] += c
    return {w: v for w, v in out.items() if v}


def ranks():
    bases = [o for k in (0, 2, 4) for o in orbits(k)]
    assert [o[0] for o in bases] == [
        (),
        (1, 0),
        (1, 2),
        (2, 2),
        (2, 3),
        (1, 0, 0, 0),
        (1, 0, 0, 1),
        (1, 0, 0, 2),
        (1, 0, 3, 2),
        (1, 2, 0, 0),
        (1, 2, 3, 0),
    ]
    cols = [{**lift(o, False), **lift(o, True)} for o in bases]
    # Lengths distinguish gauge-pair and vector-pair insertions.
    keys = sorted(set().union(*(set(c) for c in cols)), key=lambda t: (-len(t), t))
    matrix = sp.Matrix([[c.get(w, 0) for c in cols] for w in keys])
    pivots = matrix.T.rref()[1]
    counts = [sum(len(keys[i]) >= k for i in pivots) for k in (6, 4, 2, 0)]
    assert counts == [5, 9, 10, 10]
    print("dimensions by vector count", *(len(list(orbits(k))) for k in (0, 2, 4)))
    print("cumulative ranks with 6, 4, 2 and 0 vectors", *counts)
    minor = matrix.extract(pivots, [j for j in range(11) if j != 8])
    assert minor.det()
    print(
        "witness excluding column 8",
        *[keys[i] for i in pivots],
        "determinant",
        minor.det(),
    )
    vector = sp.Matrix([0, 1, 1, 0, 0, 0, 0, 1, 2, 0, 0])
    assert (matrix * vector).is_zero_matrix
    print("only kernel direction", *vector)
    # Neither the gauge-only row nor the cycle trace basis belongs to it.
    assert vector[0] == 0
    assert matrix[:, [0, 1, 8, 10]].rank() == 4


def check():
    ranks()
    # Two distinct experiments leave the same four arguments for the quintic.
    a = sp.zeros(6)
    for i, j, l in ((0, 1, 2), (1, 0, 2), (2, 3, 4), (3, 4, 0), (4, 5, 0), (5, 2, 0)):
        a[i, j] = 1
        a[i, l] = -1
    assert all(sum(a.row(i)) == 0 and a[i, i] == 0 for i in SIX)
    assert [(i, j) for i, j in combinations(SIX, 2) if a[i, j] * a[j, i]] == [(0, 1)]
    fourth = (
        sum(
            prod(a[i, j] for i, j in zip(p, p[1:] + p[:1]))
            for p in permutations((2, 3, 4, 5))
        )
        / 24
    )
    assert fourth == F(1, 6)
    gauge = fourth / 16 / 15
    gravity = -fourth * 15 / 4 / 15
    print(
        "one reciprocal pair, coefficient of adjoint quadratic",
        gauge,
        "gravity",
        gravity,
        "ratio",
        gravity / gauge,
    )
    assert gravity == -60 * gauge
    # Divide by c2-60p2 using the gravitational channels only.
    c2, c4, c6, p2, p4 = sp.symbols("c2 c4 c6 p2 p4")
    a = (
        c6 / 2
        - 5 * p2 * c4 / 8
        + (p4 / 16 + 5 * p2**2 / 32) * c2
        - 15 * p2 * p4 / 4
        - 15 * p2**3 / 8
    )
    q, r = sp.div(a, c2 - 60 * p2, domain=sp.QQ.frac_field(c2, c4, c6, p4), gens=[p2])
    assert sp.expand(2 * r - c6 + c2 * c4 / 48 - c2**3 / 14400) == 0
    print("quartic", q, "twice residual", sp.expand(2 * r))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
