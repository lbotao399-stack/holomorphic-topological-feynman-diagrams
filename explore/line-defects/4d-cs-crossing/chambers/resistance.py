"""Smoothed Ward coefficients in resistance coordinates."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from collections import defaultdict
from functools import cache
from math import factorial, prod, isqrt
from pathlib import Path
from flint import fmpz_mpoly_ctx
import json
import gaussian


def reanchor(g):
    """Use a slot disjoint from both tests for the scale."""
    a = next(
        i
        for i, (_, v) in enumerate(g.edges[: g.l])
        if v - g.l not in (g.xroot, g.yroot)
    )
    order = [a] + [i for i in range(g.l) if i != a]
    rename = {v: i for i, v in enumerate(order)}
    return (
        gaussian.GaussianLink([[rename.get(e, e) for e in t] for t in g.triples]),
        order,
    )


def shapes():
    data = json.loads(Path(__file__).with_name("gaussian.json").read_text())["shapes"]
    for t, rows in gaussian.shapes().items():
        g = gaussian.GaussianLink(t)
        if g.omit_first_split:
            continue
        n = rows[0][0]
        m = Q(len(rows), 24 * factorial(g.l))
        g, order = reanchor(g)
        wt = defaultdict(lambda: [Q(0), Q(0)])
        for k, d in enumerate(data[str(n)]["signed_weights"]):
            for w, v in d.items():
                key = tuple(order.index(int(c)) for c in w) if g.l == 4 else ()
                wt[key][k] = m * Q(v)
        if wt:
            yield n, g, dict(wt)


def path(edges, i, j):
    """Unit i to j flow on an arbitrary simple path."""
    seen = {i: [0] * len(edges)}
    q = [i]
    for v in q:
        if v == j:
            return seen[v]
        for k, (a, b) in enumerate(edges):
            if v in (a, b):
                w = a + b - v
                if w in seen:
                    continue
                seen[w] = seen[v].copy()
                seen[w][k] = 1 if a == v else -1
                q.append(w)
    raise ValueError((edges, i, j))


def cycles(edges):
    rows = []
    for k, (a, b) in enumerate(edges):
        try:
            p = path(edges[:k], b, a)
        except ValueError:
            continue
        rows.append(p + [1] + [0] * (len(edges) - k - 1))
    return list(zip(*rows))


def det(A):
    if not A:
        return 1
    return sum(
        (-1) ** j * x * det([r[:j] + r[j + 1 :] for r in A[1:]])
        for j, x in enumerate(A[0])
        if x
    )


class Metric:
    def __init__(self, edges, a):
        self.edges = edges
        self.a = a
        r = self.r = cycles(edges)
        n = self.n = len(r[0])
        I = range(n)
        A = [[sum(x * t[i] * t[j] for x, t in zip(a, r)) for j in I] for i in I]
        self.d = det(A)
        cof = [
            [
                (-1) ** (i + j) * det([t[:j] + t[j + 1 :] for t in A[:i] + A[i + 1 :]])
                for j in I
            ]
            for i in I
        ]
        self.k = [
            [-sum(s[i] * t[j] * cof[i][j] for i in I for j in I) for t in r] for s in r
        ]

    def current(self, i, j):
        p = path(self.edges, i, j)
        return [
            self.d * c + sum(m * x * y for m, x, y in zip(row, self.a, p) if y)
            for row, c in zip(self.k, p)
        ]


def simplify(g):
    deleted = {}
    edges = g.edges.copy()
    for v in [g.l + g.xroot, g.l + g.yroot]:
        i, j = (k for k, e in enumerate(edges) if v in e)
        deleted[i] = j
        a, b = edges[i]
        c, d = edges[j]
        if c == v:
            edges[j] = (a + b - v, d)
        else:
            edges[j] = (c, a + b - v)
    retained = [k for k in range(g.e) if k not in deleted]
    ix = [retained.index(deleted.get(k, k)) for k in range(g.e)]
    return [edges[k] for k in retained], tuple(deleted), ix


def parts(g):
    edges, deleted, ix = simplify(g)
    i, j = deleted
    x, y = ix[i], ix[j]
    E = len(edges)
    R = fmpz_mpoly_ctx.get(tuple("abcdefghi"[:E]))
    a = R.gens()
    l = g.l
    red = [(max(l - 1, u), max(l - 1, v)) for u, v in edges]
    Y = Metric(red, a)
    X = Metric(edges, a)
    assert Y.n == 4 and X.n == g.loops and ix[0] == 0
    ca, cb = (Y.current(v, l - 1) for v in red[y])

    @cache
    def moments(b, c):
        return 2 * (ca[b] * ca[c] + cb[b] * cb[c]) + ca[b] * cb[c] + ca[c] * cb[b]

    @cache
    def pair(b, c, d, f):
        K = Y.k
        return K[b][c] * K[d][f] + K[b][d] * K[c][f] + K[b][f] * K[c][d]

    partial = defaultdict(lambda: 0)
    jump = prod(
        1 if g.edges[k][0] == l + v else -1 for k, v in zip(deleted, (g.xroot, g.yroot))
    )
    for W, B, C, d in g.exterior():
        if i not in B or j not in B:
            continue
        b, c = sorted(ix[e] for e in B if e not in deleted)
        partial[tuple(ix[e] for e in W)] += (
            d * jump * moments(b, c) * pair(*sorted(ix[e] for e in C))
        )
    return a, edges, X, Y, {w: v * a[x] * a[y] for w, v in partial.items()}


def density(g, wt):
    a, edges, X, Y, partial = parts(g)
    for pair, weights in wt.items():
        if g.l == 3:
            n = sum(v * X.k[i][j] for (i, j), v in partial.items())
            H = X.d
        else:
            i, j = pair
            f = X.current(j, i)
            p = path(edges, j, i)
            H = sum(m * v * x for m, v, x in zip(p, f, a))
            n = sum(v * f[k] for (k,), v in partial.items())
        k = Q(-g.flag, 2 ** (g.v - 1 + 2 + int(g.l == 3)))
        yield pair, edges, n / a[0], X.d, H, Y.d, [k * t for t in weights]


def canonical(edges, l, pair):
    intern = sorted({v for e in edges for v in e if v >= l})
    tests = []
    for perm in permutations(range(2, 2 + len(intern))):
        dic = {i: int(i not in pair) for i in range(l)}
        dic.update(zip(intern, perm))
        sides = [tuple(sorted([dic[a], dic[b]])) for a, b in edges]
        key = tuple(sorted(sides))
        loc = {e: [i for i, x in enumerate(key) if e == x] for e in key}
        for poses in product(*(permutations(r) for r in loc.values())):
            order = [0] * len(key)
            for e, values in zip(loc, poses):
                for z, v in zip([i for i, x in enumerate(sides) if e == x], values):
                    order[z] = v
            tests.append((key, tuple(order)))
    first = min(x for x, _ in tests)
    return first, [p for k, p in tests if k == first]


def moved(p, perm):
    a = p.context().gens()
    return p.compose(*(a[j] for j in perm))


def smoothed(check=False):
    cores = {}
    for index, g, wt in shapes():
        samples = original(g) if check else []
        for pair, edges, n, x, h, y, w in density(g, wt):
            if check:
                verify(g, samples, pair, n, x, h, y)
            key, perms = canonical(edges, g.l, pair)
            X, H, Y = [moved(k, perms[0]) for k in (x, h, y)]
            c = cores.setdefault(key, ([X, H, Y], [0, 0], []))
            assert c[0] == [X, H, Y]
            c[-1].append((index, pair))
            f = n / y
            sym = sum(moved(f, u) for u in perms)
            for i, v in enumerate(w):
                q = Q(262144 * 9) * v / len(perms)
                assert q.denominator == 1
                if q:
                    c[1][i] += q.numerator * sym
    return cores


def original(g):
    """Direct Gaussian densities on three rational split points."""
    edges, deleted, ix = simplify(g)
    i, j = deleted
    x, y = ix[i], ix[j]
    a = tuple((k + 1) ** 2 + 5 for k in range(len(edges)))
    samples = []
    for u, v, z in [
        (Q(1, 2), Q(1, 4), Q(2, 3)),
        (Q(1, 3), Q(1, 2), Q(-1, 3)),
        (Q(1, 5), Q(3, 4), Q(2, 3)),
    ]:
        b = [Q(a[k]) for k in ix]
        for e, r in zip((i, j), (u, v)):
            for q, k in enumerate(ix):
                if k == ix[e]:
                    b[q] *= r if e == q else (1 - r)
        samples.append((g.at([1 / t for t in b]), z * a[x] * a[y] / prod(b) ** 2))
    return a, samples


def verify(g, original, pair, n, x, h, y):
    a, samples = original
    X, H, Y = map(int, (x(*a), h(*a), y(*a)))
    target = Q(0)
    for state, f in samples:
        for c, s in state.power({pair: Q(1)}):
            t = s * Y * H
            root = Q(isqrt(t.numerator), isqrt(t.denominator))
            assert root**2 == t
            target += f * c * X * Y**5 * root
    assert target == Q(-g.flag, 2 ** (g.v - 1 + 2 + int(g.l == 3))) * int(n(*a))


def powers(p):
    return sorted((tuple(map(int, k)), int(v)) for k, v in p.terms())


def digest(p):
    from hashlib import sha256

    return sha256(json.dumps(powers(p), separators=(",", ":")).encode()).hexdigest()


def minima(p):
    import numpy as np

    d = p.context().nvars()
    mask = np.array(list(product([0, 1], repeat=d))[1:-1], dtype=np.int16)
    a = np.array([k for k, v in powers(p)], dtype=np.int16)
    assert p.total_degree() <= 16
    return np.minimum.reduce(
        [(mask @ a[i : i + 512].T).min(axis=1) for i in range(0, len(a), 512)]
    )


def cores(check=False):
    """Yield edges, X, H, Y, [b,d] pairs (numerator, twice pole), original signed shapes."""
    for key, ((x, h, y), f, rows) in sorted(smoothed(check).items()):
        reduced = []
        for p in f:
            power = 9
            while p and not p % y:
                power -= 2
                p = p / y
            reduced.append((p, power) if p else None)
        yield key, x, h, y, reduced, rows


def main():
    import numpy as np

    controls = []
    for key, x, h, y, reduced, rows in cores(True):
        d = len(key)
        assert (
            x.total_degree() == d - 7
            and h.total_degree() == 2
            and y.total_degree() == 4
        )
        assert all(c == 1 for u in [x, h, y] for c in u.coeffs())
        subsets = np.array([i.bit_count() for i in range(1, 2**d - 1)])
        base = 2 * subsets - 2 * minima(x) - minima(h)
        data = []
        for r in reduced:
            if r is None:
                data.append(None)
                continue
            p, q = r
            assert d + p.total_degree() == x.total_degree() + 1 + 2 * q
            slack = base + 2 * minima(p) - q * minima(y)
            assert slack.min() > 0
            assert all(
                p.degrees()[i] <= q // 2 - 1 for i, a in enumerate(key) if a[0] == 1
            )
            data.append(
                dict(
                    twice_pole=q,
                    terms=len(p),
                    positive=sum(int(c > 0) for c in p.coeffs()),
                    unit=int(p(*([1] * d))),
                    twice_slack=int(slack.min()),
                    sha256=digest(p),
                )
            )
        controls.append(
            dict(
                edges=key,
                contributions=rows,
                denominators=[digest(u) for u in (x, h, y)],
                channels=data,
            )
        )
    assert sum(len(c["contributions"]) for c in controls) == 65
    print(json.dumps(controls, indent=1))


if __name__ == "__main__":
    main()
