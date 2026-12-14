"""Eliminate a degree-three vertex and identify the remaining odd triangle."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import factorial, prod
import json

from flint import fmpq as Q
from ibp import audit, EDGE
from mzero import gamma, w


def triangle(p):
    # Eliminate A if its degree is three, otherwise B.
    c = 2 if not p[8] or not p[3] else 3
    neighbors = [i for i in range(6) if i != c and p[EDGE[i, c]]]
    assert len(neighbors) == 3
    ratio = Q(1)
    degree = 0
    a = list(p)
    for i in neighbors:
        j, k = [v for v in neighbors if v != i]
        r = p[EDGE[i, c]]
        assert 0 < r < 13
        ratio *= gamma(13 - r) / gamma(r)
        degree += (13 - r) % 2 - r % 2
        a[EDGE[j, k]] += 13 - r
        a[EDGE[i, c]] = 0
    assert degree == -1 and max(a) < 13
    assert all(sum(a[EDGE[i, j]] for i in range(6) if i != j) == 26 for j in range(6) if j != c)
    route = (5, 5 - c, 3 - c)
    rim = tuple(a[EDGE[i, j]] for i, j in zip(route, route[1:] + route[:1]))
    hub = tuple(a[EDGE[i, 4]] for i in route)
    assert sum(rim) + sum(hub) == 39 and all(t % 2 for t in rim) and all(t % 2 == 0 for t in hub)
    return ratio, rim, hub


@cache
def angular(rim, hub):
    tilt = [13 - hub[i] - (rim[i] + rim[i - 1]) // 2 for i in range(3)]
    assert not sum(tilt)
    assert all(2 * abs(tilt[i]) < rim[i] + rim[i - 1] for i in range(3))
    ds = [(11 - v) // 2 for v in rim]
    assert min(ds) >= 0 and sum(ds) >= 4
    nodes = []
    center = 0
    for t, d in zip(tilt, ds):
        center += t
        nodes.extend(range(center - d, center + d + 1, 2))
    assert len(set(a % 2 for a in nodes)) == 1
    nodes = tuple(sorted((a - min(nodes)) // 2 for a in nodes))
    u, v = w.radial(nodes, nodes)
    u *= w.M
    X = w.X
    g = u.gcd(v)
    u, v = u // g, v // g
    assert u.degree() + 2 <= v.degree() and u(-X) * v == u * v(-X)
    assert all(not u(Q(j, 2)) for j in range(1, 11, 2))
    assert all(r <= 5 for t, r in v.roots())
    terms = w.sum_series(u, v)
    assert set(terms) <= {1, 3}
    scale = gamma(13) * prod(Q(factorial(d)) / gamma(b) for d, b in zip(ds, rim))
    return scale * terms.get(1, 0), scale * terms.get(3, 0)


def period(p):
    factor, r, h = triangle(p)
    a, b = angular(r, h)
    return tuple(Fraction(str(factor * t)) for t in (a, b, 0))


if __name__ == "__main__":
    leaves, _ = audit()
    stats = Counter()
    digest = sha256()
    for p in sorted(leaves["star"]):
        ratio, r, h = triangle(p)
        stats[min(r)] += 1
        values = period(p)
        digest.update((str(p) + str(values) + "\n").encode())
    print(
        json.dumps(
            dict(
                rows=sum(stats.values()),
                lowest_rim=dict(sorted(stats.items())),
                angular=angular.cache_info().misses,
                sha256=digest.hexdigest(),
            ),
            indent=2,
        )
    )
