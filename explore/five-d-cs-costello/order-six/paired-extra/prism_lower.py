"""Simultaneous rank recovery on the two-star face of core 59."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import prod, factorial as fact
from flint import fmpz_mpoly_ctx
from leading import sides, pairrows, chains
from periods import FOUR
from prism import (
    Q,
    w,
    X,
    Core,
    GRAPHS,
    LABELS,
    IDX,
    endpoints,
    pi_bounds,
    ratio,
    m,
    WEIGHTS,
    splits,
    series,
)


def face():
    ll = [x for x in LABELS if GRAPHS[x[0]]["core"] == 59]
    c = Core(endpoints(3691))
    S = sides(c)
    W = pairrows(c)
    w = WEIGHTS
    t = lambda k: sum(w[i] for i in k)
    vals = {k: t(k) for k in c.det}
    assert (
        len(ll) == 1036
        and all(endpoints(i) == c.edges for i, t, q in ll)
        and min(vals.values()) == -6
    )
    h = {}
    for K, i, j in W:
        h[i, j] = min(h.get((i, j), 0), t(K))

    @cache
    def met(K):
        return min(
            (h[K[0], K[j]] + met(K[1:j] + K[j + 1 :]) for j in range(1, len(K))),
            default=0,
        )

    V = {}
    for K in c.det:
        if 14 in K:
            continue
        E = tuple(i for i in range(14) if i not in K)
        for I in combinations(E, 4):
            J = tuple(i for i in E if i not in I)
            V[I, J] = met(K)

    @cache
    def mcost(m):
        (a, b), (d, f) = map(c.edges.__getitem__, m)
        F = {}
        for (k, e), side in S.items():
            if len({side[a], side[b], side[d], side[f]}) > 1:
                F[e] = min(F.get(e, 0), vals[k])
        return {
            I: sum(F[e] for e in I) + t(m)
            for I in FOUR
            if tuple(sorted(m + I)) in c.det and all(e in F for e in I)
        }

    @cache
    def target(m1, m2):
        x, y = mcost(m1), mcost(m2)
        return min(
            (d + x[I] + y[J] + 37 for (I, J), d in V.items() if I in x and J in y),
            default=0,
        )

    stats = Counter()
    hits = []
    for i, a, q in ll:
        marks = tuple(
            (e, a[j - 10] // 2) for e, b in enumerate(chains(i)) for j in b[1:-1]
        )
        marking = tuple(tuple(e for e, v in marks if v == j) for j in [0, 1])
        v = target(*marking)
        stats[v] += 1
        if v <= -28:
            hits.append((i, a, q))

    assert len(hits) == 66 and min(stats) == -28
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    old = m.MINIMUM
    try:
        m.MINIMUM = -28
        costs, blocks = m.tied(c, m.panel(c, hits), w, z)
    finally:
        m.MINIMUM = old
    assert len(blocks) == 66
    T = {}
    for i, t, q in hits:
        for k, u in blocks[i, tuple(t)].items():
            assert sum(k) == 30 and sum(v * j for v, j in zip(k, w)) == -28
            a = tuple(e + 1 for e in k)
            val = T.setdefault(a, Counter())
            for j, p in q:
                val[j] += Fraction(p) * u
    return dict(sorted(stats.items())), {a: y for a, y in T.items() if any(y.values())}


def pick(a):
    n = a[0] + a[1] + a[14] - 15
    assert 1 <= n <= 3 and a[6] + a[7] + a[12] == 19 - n
    R = []
    for (j, k, l), v in splits(n):
        for (p, r, h), u in splits(4 - n):
            z = {
                (1, 2): 2 * a[2] + 15 - 2 * a[14] + 2 * j,
                (1, 3): 2 * a[4] + 15 - 2 * a[0] + 2 * k,
                (2, 3): 2 * a[11] + 15 - 2 * a[1] + 2 * l,
                (2, 4): 2 * a[8] + 15 - 2 * a[12] + 2 * p,
                (2, 5): 2 * a[9] + 15 - 2 * a[6] + 2 * r,
                (4, 5): 2 * a[13] + 15 - 2 * a[7] + 2 * h,
                (1, 4): 2 * a[5],
                (3, 4): 2 * a[3],
                (3, 5): 2 * a[10],
            }
            D = {e: b for e, b in z.items() if 2 not in e}
            for i in [1, 3, 4, 5]:
                D[0, i] = 30 - sum(b for e, b in z.items() if i in e)
            assert max(D.values()) < 15 and list(D.values()).count(0) <= 1
            if min(D.values()) < 0:
                return None
            if D[1, 3] + D[1, 4] + D[3, 4] > 15 or D[0, 1] == 0:
                q = [0, 5, 2, 4, 3, 1]
                D = {tuple(sorted((q[i], q[j]))): b for (i, j), b in D.items()}
                if D[1, 3] + D[1, 4] + D[3, 4] > 15 or D[0, 1] == 0:
                    return None
            W = Q(v * u) * ratio(list(z.values()), [b for b in D.values() if b], 4)
            for e, i in zip(list(z)[:6], (2, 4, 11, 8, 9, 13)):
                W *= ratio([2 * a[i], z[e] - 2 * a[i]], [z[e]], 0)
            R.append((D, W))
    return R


def prism(b):
    d = 15 - b[1, 3] - b[1, 4] - b[3, 4]
    assert d >= 0 and d % 2 == 0
    n = d // 2
    for (j, k, l), mult in splits(n):
        rim = (15 - b[0, 1] + b[3, 4] + 2 * j, 15 - b[0, 4], 15 - b[0, 5], 15 - b[0, 3])
        hub = (b[1, 4] + 2 * k, b[1, 3] + 2 * l, 15 - b[4, 5], 15 - b[3, 5])
        spoke = Q(1)
        if 15 in rim:
            # Contract one dual edge when the primal link is absent.
            i = rim.index(15)
            assert i > 0
            v = list(hub)
            s, t = v[i], v[(i + 1) % 4]
            spoke = ratio([s, t], [s + t], 0)
            v[(i + 1) % 4] += v[i]
            hub = tuple(v[:i] + v[i + 1 :])
            rim = rim[:i] + rim[i + 1 :]
        assert (
            sum(rim + hub) == 15 * len(rim)
            and min(rim + hub) > 0
            and max(rim + hub) < 15
        )
        merge = ratio([15 - b[0, 1], b[3, 4] + 2 * j], [rim[0]], 0)
        yield n, rim, hub, mult * merge * spoke


def spectral(rim, hub):
    if len(rim) == 4:
        return m.spectral(rim, hub, 0)
    assert len(rim) == 3
    assert all(x % 2 for x in rim)
    d = [(13 - i) // 2 for i in rim]
    assert sum(d) >= 5
    a = [15 - hub[i] - (rim[i] + rim[i - 1]) // 2 for i in range(3)]
    assert sum(a) == 0
    margin = min(
        sum(a[i] for i in range(3) if mask >> i & 1) * 2
        + sum(rim[i] for i in range(3) if ((mask >> i) ^ (mask >> ((i + 1) % 3))) & 1)
        for mask in range(1, 7)
    )
    assert margin > 0
    nodes = []
    for i in range(3):
        t = sum(a[: i + 1])
        nodes.extend(range(t - d[i], t + d[i] + 1, 2))
    gap = max(nodes) - min(nodes)
    assert gap < 13
    z = tuple(sorted(Q(i - min(nodes), 2) for i in nodes))
    num, den = w.radial(z, z)
    num *= m.M
    g = num.gcd(den)
    num, den = num // g, den // g
    assert num.degree() + 2 <= den.degree() and num(-X) * den == num * den(-X)
    return num, den, margin, gap


@cache
def angular(rim, hub):
    num, den, margin, peak = spectral(rim, hub)
    order = max(k for z, k in den.roots())
    assert order <= 3
    c, d = series(num, den)
    coeff = ratio(list(rim + hub), list(rim), 2) * prod(
        fact((13 - b) // 2) for b in rim
    )
    return (margin, peak, order), tuple(Fraction(str(coeff)) * z for z in (c, d))


def run(costs, T):
    stats = Counter()
    count = Counter()
    results = [[Fraction(), Fraction()] for i in range(3)]
    rows = []
    failed = []
    used = {}
    for a, wt in sorted(T.items()):
        parts = pick(a)
        if not parts:
            failed.append(a)
            continue
        value = [Fraction(), Fraction()]
        for D, W in parts:
            for n, rim, hub, q in prism(D):
                stats[len(rim)] += 1
                meta, v = angular(rim, hub)
                used[rim, hub] = meta
                for i in range(2):
                    value[i] += Fraction(str(W * q)) * v[i]
        for i, j in enumerate((2, 4, 6)):
            if wt[j]:
                count[j] += 1
            for k, f in enumerate(value):
                results[i][k] += wt[j] * f
        rows.append(
            dict(
                powers=a,
                weights=[str(wt[i]) for i in (2, 4, 6)],
                value=list(map(str, value)),
            )
        )
    lo, hi = pi_bounds()

    def floor(row):
        a, b = row
        n = (a + min(b * lo**2, b * hi**2)) * 10**40 // 1
        assert (a + max(b * lo**2, b * hi**2)) * 10**40 < n + 1 and n not in (-1, 0)
        return n

    return dict(
        costs=costs,
        total=len(T),
        accepted=len(rows),
        supports=[sum(bool(r[i]) for r in T.values()) for i in (2, 4, 6)],
        included=[count[i] for i in (2, 4, 6)],
        wheels=dict(sorted(stats.items())),
        distinct=[sum(len(r) == i for r, h in used) for i in [3, 4]],
        min_margin=min(m for m, p, o in used.values()),
        gap=max(p for m, p, o in used.values()),
        order=max(o for m, p, o in used.values()),
        total_value=[list(map(str, v)) for v in results],
        floor40=list(map(floor, results)),
        terms=rows,
        remaining=failed,
    )


if __name__ == "__main__":
    print(json.dumps(run(*face()), indent=2))
