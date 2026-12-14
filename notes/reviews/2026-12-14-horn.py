"""A boundary recurrence and direct ordered integrals for the Wilson chamber checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import json

here = Path(__file__).resolve().parent
paper = here.parents[1] / "explore/line-defects/4d-cs-crossing/chambers"
source = json.loads((paper / "horn.json").read_text())


def single():
    for row in source["angular"]:
        h = Q(row["eta"])
        a, b, c = 1, 2 * (1 + h), 2 * (1 + h)
        if row["reverse"]:
            a, c = c, a
        a, b, c = 1 - Q(a, 5), -b / 5, -Q(c, 5)
        delta = 4 * c * a - b * b
        result = [Q(1)]
        for n in range(1, 12):
            rhs = (2 * c + b) * (a + b + c) ** n - b * a**n
            result.append((rhs + n * delta * result[-1]) / ((4 * n + 2) * c))
        assert list(map(str, result)) == row["values"]
    return len(source["angular"]) * 12


def minor(rows):
    K = (
        (1, 0, 0, 0),
        (1, 1, 0, 0),
        (0, 1, 1, 0),
        (0, 0, 1, 1),
        (0, 0, 0, 1),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
    )
    result = {}
    for edges in combinations(range(7), len(rows)):
        d = sum(
            (-1) ** sum(i > j for i, j in combinations(order, 2))
            * prod(K[i][j] for i, j in zip(order, rows))
            for order in permutations(edges)
        )
        if d:
            result[tuple(int(i in edges) for i in range(7))] = d * d
    return result


def multiply(P, F):
    out = Counter()
    for a, c in P.items():
        for b, d in F.items():
            out[tuple(x + y for x, y in zip(a, b))] += c * d
    return out


def ordered():
    D = minor([1, 2])
    F = [minor(rows) for rows in (range(4), [1, 2, 3], [0, 1, 2])]
    masks = [[i for i in range(7) if u >> i & 1] for u in range(128)]

    def prefixes(a):
        return [sum(a[j] for j in ix) for ix in masks]

    orders = []
    for p in permutations(range(7)):
        v = 0
        row = []
        for i in p[:-1]:
            v |= 1 << i
            row.append(v)
        orders.append(tuple(row))
    masses = [sum(f.values()) for f in F]
    assert masses == [21, 13, 13]
    depths = []
    for f in F:
        tab = [prefixes(a) for a in f]
        lo = list(map(min, zip(*tab)))
        assert all(
            any(all(t[j] == lo[j] for j in order) for t in tab) for order in orders
        )
        depths.append(lo)
    series = [Q(0)] * 3
    rows = 0
    for k in product(range(3), repeat=3):
        if sum(k) > 2:
            continue
        P = D
        for f, r in zip(F, k):
            for _ in range(r):
                P = multiply(P, f)
        poles = (1 + k[0], 2 + k[1], 2 + k[2])
        base = [sum(r * m for r, m in zip(poles, u)) for u in zip(*depths)]
        histogram = Counter()
        for a, c in P.items():
            rows += 1
            e = [x - y for x, y in zip(prefixes([i + 2 for i in a]), base)]
            assert e[-1] == 0 and min(e[1:-1]) > 0
            for A, B, C, R, S, T in orders:
                histogram[e[A] * e[B] * e[C] * e[R] * e[S] * e[T]] += c
        m = sum(Q(v, z) for z, v in histogram.items()) / prod(
            x**y for x, y in zip(masses, poles)
        )
        for n in range(sum(k), 3):
            series[n] += (
                m * (-1) ** sum(k) * (1 + k[1]) * (1 + k[2]) * comb(4 + n, n - sum(k))
            )
    result = list(map(str, series))
    assert result == source["fifth"]["initial"]
    return dict(
        monomials=rows, orders=len(orders), integrals=rows * len(orders), initial=result
    )


if __name__ == "__main__":
    print(json.dumps(dict(angular=single(), fifth=ordered()), indent=2))
