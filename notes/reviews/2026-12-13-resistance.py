"""A separate tree-flow and labelled-map verification of both Ward powers."""

from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from functools import cache
from math import factorial, prod
from pathlib import Path
from fractions import Fraction as Q
import json, sys
from flint import fmpz_mpoly_ctx, fmpz_mat

HERE = Path(__file__).resolve().parents[2] / (
    "explore/line-defects/4d-cs-crossing/chambers"
)
sys.path.insert(0, str(HERE))
import gaussian


def channels():
    data = json.load(open(HERE / "gaussian.json"))["shapes"]
    for letters, orbit in gaussian.shapes().items():
        i = orbit[0][0]
        row = data[str(i)]
        if any(row[k] for k in ("adjacent", "parallel", "square")):
            continue
        g = gaussian.GaussianLink(letters)
        free = [
            j
            for j, (_, v) in enumerate(g.edges[: g.l])
            if v - g.l not in (g.xroot, g.yroot)
        ]
        anchor = free[-1]
        ren = {0: anchor, anchor: 0}
        weights = defaultdict(lambda: [Q(0), Q(0)])
        for k, ws in enumerate(row["signed_weights"]):
            for name, v in ws.items():
                pair = (
                    ()
                    if name == "one"
                    else tuple(ren.get(j, j) for j in map(int, name))
                )
                weights[pair][k] = Q(v) * Q(len(orbit), 24 * factorial(g.l))
        if weights:
            yield i, gaussian.GaussianLink(
                [[ren.get(a, a) for a in triple] for triple in letters]
            ), weights


class Trees:
    def __init__(self, edges, vars):
        self.E = edges
        self.vars = vars
        V = sorted(set(sum((tuple(e) for e in edges), ())))
        root = V[0]
        self.d = 0
        self.c = defaultdict(int)
        for t in combinations(range(len(edges)), len(V) - 1):
            reach = {root: []}
            nxt = [root]
            for u in nxt:
                for j in t:
                    v, w = edges[j]
                    if u in (v, w):
                        z = v + w - u
                        if z not in reach:
                            reach[z] = reach[u] + [(j, 1 if v == z else -1)]
                            nxt.append(z)
            if len(nxt) < len(V):
                continue
            mon = prod(a for i, a in enumerate(vars) if i not in t)
            self.d += mon
            for u, path in reach.items():
                for j, s in path:
                    self.c[j, u] += s * mon

    def flow(self, e, u, v):
        return self.c[e, u] - self.c[e, v]

    @cache
    def wick(self, e, f):
        assert e != f
        return self.flow(e, *self.E[f]) / self.vars[f]


def parts(g):
    tests = (g.xroot + g.l, g.yroot + g.l)
    edge = g.edges.copy()
    special = []
    flip = 1
    rm = []
    for v in tests:
        first, last = [j for j, e in enumerate(edge) if v in e]
        for j, loc in ((first, 1), (last, 0)):
            if edge[j][loc] != v:
                edge[j] = edge[j][::-1]
                flip *= -1
        special.append(first)
        rm.append(last)
    reduced = [j for j in range(g.e) if j not in rm]
    links = [
        (edge[j][0], edge[rm[special.index(j)]][1] if j in special else edge[j][1])
        for j in reduced
    ]
    tests = [reduced.index(j) for j in special]
    return reduced, links, rm, tests, flip


def incidence(g, W, B):
    e = g.edges

    def row(j, t):
        a, b = e[j]
        z = [0] * (g.l + 3 * g.v)
        for v, s in ((a, 1), (b, -1)):
            if v < g.l:
                if t == 0:
                    z[v] = s
            else:
                z[g.l + 3 * (v - g.l) + t] = s
        return z

    mat = [
        [1] + [0] * (g.l + 3 * g.v - 1),
        [-x for x in row(0, 1)],
        row(0, 0),
        [-x for x in row(0, 2)],
    ]
    for j in range(1, g.e):
        for t in range(3):
            if t != (0 if j in W else 2 if j in B else 1):
                mat.append(row(j, t))
    return int(fmpz_mat(mat).det())


def direct(g, weights):
    red, edges, removed, tests, flip = parts(g)
    n = len(red)
    R = fmpz_mpoly_ctx.get(tuple("abcdefghi"[:n]))
    a = R.gens()
    transverse = [tuple(0 if v < g.l else v for v in pair) for pair in edges]
    Y = Trees(transverse, a)
    X = Trees(edges, a)
    assert Y.d.total_degree() == 4 and X.d.total_degree() == g.loops
    c0, c1 = transverse[tests[1]]

    @cache
    def spectral(i, j):
        p, q = Y.c[i, c0], Y.c[i, c1]
        r, s = Y.c[j, c0], Y.c[j, c1]
        return ((2 * p + q) * (2 * r + s) + 3 * q * s) / 2

    byW = defaultdict(int)
    for W in combinations(range(1, n), g.loops):
        if min(red[k] for k in W) < g.l:
            continue
        for B in combinations(
            [j for j in range(1, n) if j not in W and j not in tests], 2
        ):
            A = [red[k] for k in W]
            d = incidence(g, A, [red[k] for k in B] + removed)
            if not d:
                continue
            i, j, k, m = [x for x in range(1, n) if x not in B + W]
            re = (
                Y.wick(i, j) * Y.wick(k, m)
                + Y.wick(i, k) * Y.wick(j, m)
                + Y.wick(i, m) * Y.wick(j, k)
            )
            byW[W] += d * spectral(*B) * re
    for pair, ws in weights.items():
        if pair:
            i, j = pair
            H = Trees([tuple(i if v == j else v for v in e) for e in edges], a).d
            long = sum(z * X.flow(k, j, i) for (k,), z in byW.items())
        else:
            H = X.d
            long = sum(z * X.wick(i, j) for (i, j), z in byW.items())
        sign = -g.flag * flip
        den = 2 ** (g.v + 1 + int(not pair))
        f = (a[tests[0]] * a[tests[1]] * long) / a[0]
        yield edges, pair, (X.d, H, Y.d), f, [x * sign / den for x in ws]


def maps(edges, l, pair):
    bulk = sorted(set(x for e in edges for x in e if x >= l))
    data = defaultdict(list)
    for p in permutations(range(2, 2 + len(bulk))):
        d = dict(zip(bulk, p))
        d.update({j: int(j not in pair) for j in range(l)})
        moved = [tuple(sorted(d[x] for x in e)) for e in edges]
        key = tuple(sorted(moved))

        def inject(ids, order):
            if not ids:
                yield order
                return
            for j in ids:
                if key[j] == moved[len(order)]:
                    yield from inject(ids - {j}, order + (j,))

        data[key].extend(inject(set(range(len(edges))), ()))
    k = min(data)
    return k, data[k]


def run():
    data = {}
    for i, g, w in channels():
        for edges, pair, (X, H, Y), f, ws in direct(g, w):
            key, maps0 = maps(edges, g.l, pair)
            a = X.context().gens()

            def move(poly, perm):
                return poly.compose(*(a[j] for j in perm))

            denom = [move(z, maps0[0]) for z in (X, H, Y)]
            den, acc, ids = data.setdefault(key, (denom, [0, 0], []))
            assert den == denom
            ids.append(i)
            same = sum(move(f, p) for p in maps0)
            for j, w in enumerate(ws):
                m = 2359296 * w / len(maps0)
                assert m.denominator == 1
                acc[j] += m.numerator * same
    rows = json.load(open(HERE / "resistance.json"))
    report = []
    for i, row in enumerate(rows):
        key = tuple(map(tuple, row["edges"]))
        denom, nums, labels = data[key]
        assert sorted(labels) == sorted(a for a, b in row["contributions"])
        assert [digest(p) for p in denom] == row["denominators"]
        Y = denom[2]
        numerators = []
        for p, flags in zip(nums, row["channels"]):
            if not flags:
                assert not p
                numerators.append(None)
                continue
            q = flags["twice_pole"]
            f = p / Y ** ((11 - q) // 2)
            assert digest(f) == flags["sha256"]
            n = len(key)
            assert len(f) == flags["terms"] and f(*([1] * n)) == flags["unit"]
            # Every free slot has its own endpoint in X. Two of them
            # coalesce in H. All meet in Y.
            x = [(a if a >= 2 else k + n, b) for k, (a, b) in enumerate(key)]
            h = [(a if a != 1 else k + n, b) for k, (a, b) in enumerate(key)]
            y = [(max(a, 1), b) for a, b in key]
            powers = [tuple(map(int, b)) for b, c in f.terms()]
            slack = Counter()
            for m0 in range(1, (1 << n) - 1):
                c = [j for j in range(n) if m0 >> j & 1]
                m = min(sum(z) if len(c) > 1 else z for z in take(*c)(powers))
                val = 2 * (len(c) + m - rank(x, c)) - rank(h, c) - q * rank(y, c)
                slack[val] += 1
            assert min(slack) == flags["twice_slack"] and min(slack) > 0
            numerators.append(
                dict(
                    terms=len(f),
                    minimum=min(slack),
                    tight=slack[min(slack)],
                    subsets=sum(slack.values()),
                )
            )
            if i == 2:
                a, b, c, d, e, f0, g, h0 = f.context().gens()
                X = e + f0 + g
                H = (a + b) * X + e * (f0 + g)
                T = a * b * X + a * g * (e + f0) + b * f0 * (e + g) + e * f0 * g
                assert denom == [X, H, (c + d) * (T + h0 * H) + c * d * H]
                assert f == 96 * e * (c + d) ** 2 * (
                    (T + 2 * a * b * X) * (f0**2 + g**2)
                    + 2 * e * f0 * g * (a * f0 + b * g)
                )
        report.append(dict(index=i, count=len(labels), channels=numerators))
    assert len(data) == len(rows) == 7 and sum(a["count"] for a in report) == 65
    return dict(
        shapes=len({i for _, _, ids in data.values() for i in ids}),
        channels=report,
        bridge=bridge(),
    )


def take(*indices):
    from operator import itemgetter

    op = itemgetter(*indices)
    return lambda powers: map(op, powers)


def rank(edges, selected):
    color = {v: v for pair in edges for v in pair}
    n = 0
    for j in selected:
        u, v = map(color.get, edges[j])
        if u == v:
            n += 1
        else:
            color = {k: (u if val == v else val) for k, val in color.items()}
    return n


def digest(p):
    from hashlib import sha256

    terms = sorted(
        (list(map(int, power)), int(coefficient)) for power, coefficient in p.terms()
    )
    return sha256(json.dumps(terms, separators=(",", ":")).encode()).hexdigest()


def bridge():
    import sympy as s

    t = s.symbols("t", positive=True)
    r = 1 / t - 1
    L = -s.log(t)
    a, b = L - r / (1 + r), r - 2 * L + r / (1 + r)
    c, d = (r - L) / r**2, (r**2 / 2 - r + L) / r**3
    boundary = 8 * t * L / (1 - t) + t * (2 - 6 * t) * L**2 / (1 - t) ** 2
    assert (
        s.factor(
            2 * (((1 + 3 * r) * a - 2 * b) * c + 2 * (b - r * a) * d)
            - 2
            + 2 * L**2 / (1 - t)
            - boundary.diff(t)
        )
        == 0
    )
    assert s.limit(boundary, t, 0, "+") == 0 and s.limit(boundary, t, 1, "-") == 4
    factor = Q(96, 2359296) * Q(8, 15)
    return dict(pi2_b=[str(factor * 6), str(-factor * 4)], d=0)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
