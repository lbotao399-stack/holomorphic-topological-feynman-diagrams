"""Integral powers on both diagonals and at least one vacant, dimension 13."""

from collections import Counter
from functools import cache
from pathlib import Path
from math import factorial, prod
import sys
from flint import fmpq as Q
from reduce import EDGES, E, V, check, solve, ACT, ZERO

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "unaligned"))
from mzero import gamma, flip, EDGES as OTHER, w, initial
from star import angular

sys.path.pop(0)
import bond


def cycle(p, rim, center):
    e = tuple(p[E[i, j]] for i, j in zip(rim, rim[1:] + rim[:1]))
    h = tuple(p[E[i, center]] for i in rim)
    assert all(x % 2 for x in e) and sum(e) + sum(h) == 13 * len(rim)
    return e, h


@cache
def radial(nodes):
    n = len(nodes)
    a, b = w.radial(nodes, nodes)
    X = w.X
    a = a(2 * X) * (2 ** (2 * n - 1)) * w.M
    b = b(2 * X)
    g = a.gcd(b)
    a, b = a // g, b // g
    assert a.degree() + 2 <= b.degree() and a(-X) * b == a * b(-X)
    sums = Counter()
    result = Counter()
    total = 0
    for root, power in b.roots():
        node = int(2 * root)
        assert 2 * root == node and power <= 7
        total += power
        den = (b // ((X - root) ** power))(X + root)
        num = a(X + root)
        coeff = []
        for i in range(power):
            h = (num[i] - sum(coeff[j] * den[i - j] for j in range(i))) / den[0]
            coeff.append(h)
            k = power - i
            result[0] += initial(node, k) * h
            sums[node % 2, k] += h
    assert total == b.degree()
    for (integer, k), h in sums.items():
        if h:
            assert not k % 2
            zeta = (-1) ** (k // 2 + 1) * 2 ** (k - 1) * w.bernoulli(k) / factorial(k)
            result[k] += h * zeta * (1 if integer else 2**k - 1)
    return tuple(Q(result[k]) for k in (0, 2, 4, 6))


def ring(rim, hub):
    ds = tuple((11 - b) // 2 for b in rim)
    assert min(ds) >= 0 and sum(ds) >= 3
    c = w.shifts(rim, hub, 0, 0)
    assert w.margin(rim, c) > 0
    nodes = tuple(sorted(a for t, d in zip(c, ds) for a in range(t - d, t + d + 1, 2)))
    key = min(tuple(i - nodes[0] for i in nodes), tuple(nodes[-1] - i for i in reversed(nodes)))
    scale = w.gamma(13) * prod(Q(factorial(d)) / gamma(b) for d, b in zip(ds, rim))
    return tuple(x * scale for x in radial(key))


def classify(p):
    check(p)
    assert not min(p[4:6]) and not min(p[4:]) and p.count(0) >= 2
    if not p[4] and not p[5]:
        return "rim", p
    if not p[14]:
        return "bond", p
    for label, k in (("star", 6), ("reflection", 7)):
        for f in ACT:
            q = f(p)
            if q[4] == q[k] == 0:
                return label, q
    raise ValueError(p)


@cache
def terminal(p):
    label, q = classify(p)
    if label == "rim":
        return ring(*cycle(q, (0, 1, 2, 3), 4)) + (ZERO,) * 6
    if label == "bond":
        return bond.period(p)
    if label == "star":
        a = list(q)
        coeff = Q(1)
        for i in (1, 3, 5):
            r = q[E[i, 0]]
            assert 0 < r < 13
            coeff *= gamma(13 - r) / gamma(r)
            j, k = sorted({1, 3, 5} - {i})
            a[E[j, k]] += 13 - r
            a[E[i, 0]] = 0
        assert max(a) < 13 and all(sum(a[E[i, j]] for i in V if i != j) == 26 for j in V if j)
        u, v = angular(*cycle(a, (1, 2, 3), 4))
        return (ZERO, coeff * u, coeff * v) + (ZERO,) * 7
    z = tuple(q[E[i]] for i in OTHER)
    z, coeff, k = flip(z, 4, 0, 3)
    assert k == 4
    a = tuple(z[OTHER.index(e)] for e in EDGES)
    u, v, t, r = ring(*cycle(a, (0, 1, 2, 4), 3))
    assert r == 0
    return (ZERO, coeff * u, coeff * v, coeff * t) + (ZERO,) * 6


def exterior(p):
    assert min(p[4:6]) == min(p[4:]) == 0
    if p.count(0) >= 2:
        return terminal(p)


@cache
def basis():
    return solve(HERE / "diagonal.txt", exterior)
