"""Physical sixth power on the two-star face of core 59."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import prod, factorial as fact
import json

from flint import fmpz_mpoly_ctx
import mixed_wheel as m
from mixed_wheel import Q, w, X, Core, GRAPHS, LABELS, IDX, endpoints, pi_bounds, ratio

LINKS = [
    (0, 2),
    (0, 1),
    (1, 2),
    (3, 4),
    (1, 3),
    (1, 4),
    (4, 6),
    (2, 6),
    (2, 4),
    (2, 5),
    (3, 5),
    (2, 3),
    (5, 6),
    (4, 5),
    (0, 3),
]
WEIGHTS = [-int(i in (0, 1, 6, 7, 12, 14)) for i in IDX]


def face():
    labels = [
        row for row in LABELS if GRAPHS[row[0]]["core"] == 59 and 6 in dict(row[2])
    ]
    assert len(labels) == 15
    c = Core(endpoints(3691))
    assert all(endpoints(i) == c.edges for i, t, q in labels)
    trees = {}
    for k in combinations(IDX, 6):
        R = {0}
        for _ in range(6):
            for i in k:
                a, b = LINKS[i]
                if a in R or b in R:
                    R.update((a, b))
        if len(R) == 7:
            trees[k] = 1
    assert set(trees) == set(c.det) and len(trees) == 1488
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    old = m.MINIMUM
    try:
        m.MINIMUM = -28
        answers, blocks = m.tied(c, m.panel(c, labels), WEIGHTS, z)
    finally:
        m.MINIMUM = old
    key = (3691, (0, 3, 1, 2))
    assert list(blocks) == [key]
    assert dict(next(q for i, t, q in labels if (i, tuple(t)) == key)) == {
        2: "-188",
        4: "-9",
        6: "-1",
    }
    polynomial = (
        z[0] ** 6
        * z[1] ** 4
        * z[6] ** 4
        * z[7] ** 6
        * z[12] ** 4
        * z[14] ** 4
        * (z[3] + z[5] + z[10]) ** 2
    )
    assert {
        tuple(map(int, k)): Fraction(int(v), 28800)
        for k, v in polynomial.to_dict().items()
    } == blocks[key]
    costs = [[i, t, *answers[i, tuple(t)]] for i, t, q in labels]
    return costs, [(tuple(i + 1 for i in u), v) for u, v in sorted(blocks[key].items())]


def splits(n):
    for s in product(range(n + 1), repeat=3):
        if sum(s) == 2 * n:
            yield s, fact(n) // prod(fact(n - p) for p in s)


def star(a, s, t):
    j, k, l = s
    p, r, h = t
    d = {
        (1, 2): 7 + 2 * j,
        (1, 3): 3 + 2 * k,
        (2, 3): 7 + 2 * l,
        (2, 4): 7 + 2 * p,
        (2, 5): 7 + 2 * r,
        (4, 5): 3 + 2 * h,
        (1, 4): 2 * a[5],
        (3, 4): 2 * a[3],
        (3, 5): 2 * a[10],
    }
    merge = prod(
        Q(2, d[e] - 2) for e in [(1, 2), (1, 3), (2, 3), (2, 4), (2, 5), (4, 5)]
    )
    v = [b for b in d.values()]
    D = {e: b for e, b in d.items() if 2 not in e}
    for i in (1, 3, 4, 5):
        D[0, i] = 30 - sum(b for e, b in d.items() if i in e)
    assert min(D.values()) > 0 and max(D.values()) < 15 and sum(D.values()) == 60
    return D, merge * ratio(v, list(D.values()), 4)


def prism(b):
    d = 15 - b[1, 3] - b[1, 4] - b[3, 4]
    assert d >= 0 and d % 2 == 0
    n = d // 2
    for (j, k, l), mult in splits(n):
        rim = (15 - b[0, 1] + b[3, 4] + 2 * j, 15 - b[0, 4], 15 - b[0, 5], 15 - b[0, 3])
        hub = (b[1, 4] + 2 * k, b[1, 3] + 2 * l, 15 - b[4, 5], 15 - b[3, 5])
        assert sum(rim + hub) == 60 and min(rim + hub) > 0 and max(rim + hub) < 15
        merge = ratio([15 - b[0, 1], b[3, 4] + 2 * j], [rim[0]], 0)
        yield n, rim, hub, mult * merge


def wheels(a):
    out = Counter()
    census = Counter()
    for s, v in splits(2):
        for t, z in splits(2):
            b, beta = star(a, s, t)
            for n, rim, hub, u in prism(b):
                out[rim, hub] += v * z * beta * u
                census[n] += 1
    return census, out


@cache
def angular(rim, hub):
    num, den, margin, peak = m.spectral(rim, hub, 0)
    order = max(k for z, k in den.roots())
    assert order <= 3
    c, d = series(num, den)
    coeff = ratio(list(rim + hub), list(rim), 2) * prod(
        fact((13 - b) // 2) for b in rim
    )
    return (margin, peak, order), tuple(Fraction(str(coeff)) * z for z in (c, d))


def series(num, den):
    result = Counter()
    coeff = Counter()
    tot = 0
    for node, power in den.roots():
        tot += power
        j = 2 * node
        assert int(j) == j and power <= 3 and abs(j) <= 12
        bottom = (den // ((X - node) ** power))(X + node)
        top = num(X + node)
        a = []
        for s in range(power):
            v = (top[s] - sum(a[l] * bottom[s - l] for l in range(s))) / bottom[0]
            a.append(v)
            k = power - s
            n = 13 - int(j)
            coeff[k, n % 2] += v
            result[0] -= v * sum(Q(2, r) ** k for r in range(1 if n % 2 else 2, n, 2))
    assert tot == den.degree()
    for (k, odd), v in coeff.items():
        if v:
            assert k == 2
            result[k] += v * Q(3 if odd else 1, 6)
    return tuple(Fraction(str(result[i])) for i in (0, 2))


def check_prism():
    faces = ((1, 3, 0), (1, 4, 0), (5, 4, 0), (5, 3, 0), (5, 3, 4), (1, 3, 4))
    edges = list(combinations((0, 1, 3, 4, 5), 2))
    edges.remove((1, 5))
    dual = [tuple(i for i, f in enumerate(faces) if set(e) <= set(f)) for e in edges]
    assert all(len(e) == 2 for e in dual)

    def tree(N, E):
        C = {0}
        for _ in range(N - 1):
            for a, b in E:
                if a in C or b in C:
                    C.update((a, b))
        return len(C) == N

    for k in combinations(range(9), 4):
        assert tree(5, [edges[i] for i in k]) == tree(
            6, [dual[i] for i in range(9) if i not in k]
        )


def run():
    check_prism()
    costs, terms = face()
    result = [Fraction(0), Fraction(0)]
    params = {}
    stats = Counter()
    rows = []
    for a, v in terms:
        census, part = wheels(a)
        local = [Fraction(0), Fraction(0)]
        for (rim, hub), weight in sorted(part.items()):
            meta, t = angular(rim, hub)
            params[rim, hub] = meta
            for i, f in enumerate(t):
                local[i] += Fraction(str(weight)) * f
        stats += census
        rows.append(
            dict(
                powers=a,
                coefficient=str(v),
                counts=[census[i] for i in range(5)],
                value=list(map(str, local)),
            )
        )
        for i, f in enumerate(local):
            result[i] += f * v
    low, high = pi_bounds()
    a, b = result
    n = (a + min(b * low**2, b * high**2)) * 10**40 // 1
    assert n > 0 and (a + max(b * low**2, b * high**2)) * 10**40 < n + 1
    return dict(
        cotrees=1488,
        costs=costs,
        terms=rows,
        total_terms=sum(stats.values()),
        counts=[stats[i] for i in range(5)],
        distinct=len(params),
        margin=min(a for a, b, c in params.values()),
        twice_max_gap=max(b for a, b, c in params.values()),
        order=max(c for a, b, c in params.values()),
        value=list(map(str, result)),
        floor40=n,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
