"""Lambda_g intersections with two Abel differences and four-plane coefficients."""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path

import numpy as np


@cache
def hodge(g):
    if not g:
        return F(1)
    # Invert sin(t/2)/(t/2).
    return -sum(
        F((-1) ** j, 4**j * factorial(2 * j + 1)) * hodge(g - j)
        for j in range(1, g + 1)
    )


@cache
def pairing(g, powers, edges):
    n = len(powers)
    assert len(edges) + sum(powers) == 2 * g - 3 + n
    assert n in (2, 3)
    if not edges:
        return hodge(g) * factorial(sum(powers)) / prod(factorial(x) for x in powers)
    if max(Counter(edges).values()) > g:
        return F(0)

    (i, j), *rest = edges
    value = F(0)
    for mark in (i, j):
        higher = tuple(z + (k == mark) for k, z in enumerate(powers))
        value += pairing(g, higher, tuple(rest))
    # A separating node lies between i and j, and is last on each side.
    free = [v for v in range(n) if v not in (i, j)]
    for b in product((0, 1), repeat=len(free)):
        left = (i,) + tuple(t for t, flag in zip(free, b) if flag)
        right = (j,) + tuple(t for t, flag in zip(free, b) if not flag)
        slots = (left, right)
        psi = [tuple(powers[k] for k in side) + (0,) for side in slots]
        count = [len(side) - 2 - sum(p) for side, p in zip(slots, psi)]
        args = [[], []]
        crossing = []
        for a, c in rest:
            if a in left and c in left:
                args[0].append(tuple(sorted((left.index(a), left.index(c)))))
            elif a in right and c in right:
                args[1].append(tuple(sorted((right.index(a), right.index(c)))))
            else:
                if c in left:
                    a, c = c, a
                crossing.append((left.index(a), right.index(c)))
        for side in product((0, 1), repeat=len(crossing)):
            faces = []
            genera = []
            for s in (0, 1):
                face = tuple(
                    sorted(
                        args[s]
                        + [
                            (edge[s], len(slots[s]))
                            for edge, t in zip(crossing, side)
                            if t == s
                        ]
                    )
                )
                faces.append(face)
                genus, parity = divmod(len(face) - count[s], 2)
                if parity or genus < 0 or 2 * genus + len(slots[s]) < 2:
                    break
                genera.append(genus)
            else:
                assert sum(genera) == g
                value -= prod(pairing(t, p, z) for t, p, z in zip(genera, psi, faces))
    return value / 2


def axis(g):
    return 24**g * pairing(g, (0, 0, 0), ((0, 2),) * g + ((1, 2),) * g)


def axis_assignments(g):
    n = 2 * g + 3
    for i, j, k in permutations(range(n), 3):
        rest = [r for r in range(n) if r not in (i, j, k)]
        for chosen in combinations(rest, g):
            row = [1] * n
            for r in chosen:
                row[r] = 0
            row[i], row[j], row[k] = 2, 3, 4
            yield row


def tabulated(g, source):
    n = 2 * g + 3
    data = json.loads(
        (source / ("ninth.json" if g == 3 else "eleventh.json")).read_text()
    )
    vectors = np.array(list(axis_assignments(g)), dtype=np.int8)
    mult = factorial(g) ** 2
    assert len(vectors) * mult == factorial(n)
    # Four coordinate covectors and the balancing wave.
    det = np.zeros((5,) * 4, dtype=np.int64)
    for t in permutations(range(5), 4):
        missing = next(j for j in range(5) if j not in t)
        parity = (-1) ** sum(u > v for i, u in enumerate(t) for v in t[i + 1 :])
        if missing < 4:
            parity *= (-1) ** (4 - missing) * (g if missing < 2 else 1)
        det[t] = parity

    @cache
    def volume(labels, mask):
        inputs = tuple(vectors[:, pos] for i, pos in enumerate(labels) if mask >> i & 1)
        assert len(inputs) == 4
        return det[inputs]

    def column(masks, labels):
        return prod(volume(labels, m) for m in masks)

    if g == 3:
        sums = [int(column(row, tuple(range(n))).sum()) for row in data["basis"]]
    else:
        left = [column(row, (0, 1, 2, 3, 4, 5)) for row in data["left"]]
        right = [column(row, (0, 1, 6, 7, 8, 9, 10)) for row in data["right"]]
        sums = [int(left[i] @ right[j]) for i, j in data["pairs"]]
    volume.cache_clear()
    return mult * sum(F(c) * v for c, v in zip(data["coefficients"], sums, strict=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    base = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) > 1
        else Path(__file__).resolve().parent.parent
    )
    for g in range(1, 8):
        value = axis(g)
        assert value == F(6**g * factorial(g) ** 2, factorial(2 * g + 1))
        print("genus", g, "Hodge number", hodge(g), "axis", value)
        if g in (3, 4):
            direct = tabulated(g, base)
            print("table primitive", 2 * g + 3, direct)
            assert direct == -value
