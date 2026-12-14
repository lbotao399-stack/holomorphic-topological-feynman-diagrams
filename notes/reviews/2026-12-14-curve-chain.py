"""Incidence-direction tests and integrated two-edge matrices."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, prod
from random import Random
from itertools import combinations, product
import json
import networkx as nx
from flint import nmod_mat, fmpz_mat

PRIME = 2147483647


def count(h, d, n, edges):
    tight = []
    for support in range(1, 1 << (n + 2)):
        if support.bit_count() < 2:
            continue
        covered = frozenset(
            e for e, (a, b) in enumerate(edges) if support >> a & 1 and support >> b & 1
        )
        both = (support & 3) == 3
        limit = h * (support.bit_count() - 1) - 1
        if both:
            limit = h * (support.bit_count() - 2) + d
        if (h - 1) * len(covered) > limit:
            return None
        if both and d and (h - 1) * len(covered) == limit:
            tight.append(covered)
    if not d:
        return frozenset()
    core = frozenset.intersection(*tight)
    assert core in tight and core
    return core


def direction(h, n, edges, x, axis=None):
    data = []
    for i, (a, b) in enumerate(edges):
        for r in range(h):
            line = [0] * (len(edges) + h * n + int(axis is not None))
            line[i] = x[b][r] - x[a][r]
            for q, sgn in [(a, -1), (b, 1)]:
                if q >= 2:
                    line[len(edges) + h * (q - 2) + r] = sgn
                elif axis == r and q == 1:
                    line[-1] = sgn
            data.append(line)
    return nmod_mat(data, PRIME).rank()


def census():
    stats = Counter()
    rng = Random(937)
    atlas = nx.graph_atlas_g()
    for h, d in product(range(2, 7), range(2)):
        for q in range(1, 7):
            n = (h - 1) * q - d
            e = h * q - d
            if n > 5:
                break
            for g in atlas:
                if len(g) != n + 2 or g.size() != e or not nx.is_connected(g):
                    continue
                for a, b in combinations(g, 2):
                    order = [a, b] + sorted(set(g) - {a, b})
                    edges = sorted(
                        tuple(sorted((order.index(u), order.index(v))))
                        for u, v in g.edges()
                    )
                    core = count(h, d, n, edges)
                    if core is None:
                        continue
                    x = [[0] * h, [1] + [0] * (h - 1)] + [
                        [rng.randrange(PRIME) for _ in range(h)] for _ in range(n)
                    ]
                    assert direction(h, n, edges, x) == h * e - d
                    if d:
                        assert direction(h, n, edges, x, 1) == h * e
                        assert direction(h, n, edges, x, 0) == h * e - 1
                        if e > 1:
                            for i in range(e):
                                assert direction(
                                    h, n, edges[:i] + edges[i + 1 :], x
                                ) == h * (e - 1) - (i not in core)
                    stats[(h, d, n, e, len(core))] += 1
    return [[*k, v] for k, v in sorted(stats.items())]


def powers(k):
    return [(k - i - j, i, j) for i in range(k + 1) for j in range(k - i + 1)]


def moments(a, b, j):
    return sum(
        Fraction(
            comb(j, k) * (-1) ** (j - k) * factorial(a + k) * factorial(b),
            2 ** (j - k) * factorial(a + b + k + 1),
        )
        for k in range(j + 1)
    )


def apply(u, v, word):
    j, p, r = word
    if (p, r) != (u[1] + v[1], u[2] + v[2]):
        return 0
    a, b = u[0], v[0]
    out = 0
    for i, l in product(range(a + 1), range(b + 1)):
        t = i + l
        if t > j:
            continue
        c = comb(a, i) * comb(b, l) * (-1) ** l * factorial(a + b - t + 1)
        out += (
            c
            * factorial(j)
            // factorial(j - t)
            * moments(sum(v) - b + l, sum(u) - a + i, j - t)
        )
    return out * factorial(p) * factorial(r + 1) * (-1) ** (sum(u) + b)


def rotate(k, s):
    ans = []
    for t in powers(k):
        D = {(0, 0, 0): 1}
        for count, (a, b, c) in zip(
            t, [(1 - s * s, -2 * s, 0), (2 * s, 1 - s * s, 0), (0, 0, 1 + s * s)]
        ):
            for _ in range(count):
                new = Counter()
                for powers0, n in D.items():
                    for i, x in enumerate((a, b, c)):
                        if x:
                            w = list(powers0)
                            w[i] += 1
                            new[tuple(w)] += x * n
                D = new
        ans.append([D.get(y, 0) for y in powers(k)])
    return ans


def integrated(a, b):
    slots = list(product(powers(a), powers(b)))

    def exact(f):
        assert f.denominator == 1
        return int(f)

    rows = [
        list(
            map(
                exact,
                [
                    apply(u, v, w) * 2 ** (a + b) * factorial(a + b + 1)
                    for u, v in slots
                ],
            )
        )
        for m in range(a + b + 1)
        for w in powers(m)
    ]
    ranks = []
    matrices = []
    for s in range(min(a, b) + 1):
        X, Y = rotate(a, s), rotate(b, s)
        rot = fmpz_mat([[x * y for x in l for y in r] for l in X for r in Y])
        matrices.extend((fmpz_mat(rows) * rot.transpose()).tolist())
        rank = fmpz_mat(matrices).rank()
        assert rank == len(slots) - comb(a + 1 - s, 2) * comb(b + 1 - s, 2)
        ranks.append(rank)
    return dict(orders=[a, b], columns=len(slots), ranks=ranks)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                atlas=census(),
                integrated=[integrated(a, b) for a in range(5) for b in range(5)],
            ),
            indent=1,
        )
    )
