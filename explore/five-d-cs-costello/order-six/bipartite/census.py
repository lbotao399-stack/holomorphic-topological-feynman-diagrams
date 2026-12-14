"""Exhaust the positive integral sectors with four odd rim exponents down to -3."""

from itertools import product
from reduce import ACT, GROUP, TRIS


def census():
    for r in product(range(-3, 12, 2), repeat=4):
        if any(tuple(r[i] for i in g[:4]) < r for g in GROUP):
            continue
        for u, v in product(range(0, 13, 2), repeat=2):
            t = sum(r) + u + v - 26
            if not 0 < t < 13 or u == v == 0:
                continue
            margins = tuple(26 - r[i] - r[i - 1] - (u, v)[i % 2] for i in range(4))
            choices = [range(max(2, s - 12), min(13, s), 2) for s in margins]
            for a, b, c in product(*choices[:3]):
                d = 26 - t - a - b - c
                if d not in choices[3]:
                    continue
                x = (a, b, c, d)
                p = r + (u, v) + x + tuple(m - y for m, y in zip(margins, x)) + (t,)
                if any(p[i] + p[j] + p[k] >= 26 for i, j, k in TRIS):
                    continue
                if all(p <= f(p) for f in ACT):
                    yield p


def counts(diag, interior):
    left = {p for p in census()}
    assert set(diag).isdisjoint(interior) and left == set(diag) | set(interior)
    return [sum(len({f(p) for f in ACT}) for p in d) for d in (diag, interior)]
