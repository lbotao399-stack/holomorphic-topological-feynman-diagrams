"""Independent all-direction lower minors and shifted angular checks on 383–385."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import json
import runpy
import sys

import networkx as nx
import sympy as S
from flint import fmpq

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "explore/five-d-cs-costello/order-six"
sys.path[:0] = [str(BASE / "six-core"), str(BASE / "aligned-currents")]
import two
import scalar

C, D = S.symbols("c d")
FACE = (0, 1, 3, 5)
EDGES = tuple(map(tuple, json.loads((BASE / "six-core/two.json").read_text())["383"]["edges"]))


def data(v, n):
    a, b, c, d, e, f, g, h, i = v
    r = [a, 2 * n - a - c - h, 2 * n - b - e - i, b]
    s = [d, c, 2 * n - c - i - d - g, i]
    H = (a + b + d + f - 2 * n) // 2
    ell = [n - s[j] - (r[j] + r[j - 1]) // 2 + H * (j % 2 == 0) for j in range(4)]
    assert sum(ell) == 0
    gap = []
    for mask in range(1, 15):
        marked = lambda j: mask >> (j % 4) & 1
        cost = sum(b for i, b in enumerate(r) if marked(i) != marked(i + 1))
        tilt = sum(x for i, x in enumerate(ell) if marked(i))
        gap.append(cost - 2 * abs(tilt) - 2 * H * (marked(0) != marked(2)))
    return r, ell, H, gap


def cotrees():
    records = Counter()
    gaps = Counter()
    delta = Counter()
    good = []
    single = defaultdict(set)
    for m in combinations(range(9), 4):
        g = nx.Graph([e for j, e in enumerate(EDGES) if j not in m])
        if len(g) != 6 or not nx.is_tree(g):
            continue
        H = len(set(m).intersection(FACE)) - 2
        records[H] += 1
        if H < 0:
            (i,) = set(m).intersection(FACE)
            single[i].add(tuple(tuple(nx.shortest_path(g, 1, v)) for v in (2, 7, 8)))
            continue
        v = tuple(2 * int(i in m) for i in range(9))
        r, _, h, offset = data(v, 2)
        assert H == h and min(offset) >= 0 and max(r) <= 2
        e = sum(r) - 2 * H - 6
        assert e <= 0
        delta[e] += 1
        gaps.update([x // 2 for x in offset])
        good.append(v)
    assert len(single) == 4 and all(len(r) == 1 for r in single.values())
    return good, dict(
        hits=dict(sorted(records.items())),
        cut_increments=dict(sorted(gaps.items())),
        decay_change=dict(sorted(delta.items())),
    )


def coefficients():
    cols = {
        tuple(p): {k: S.Rational(x) for k, x in r}
        for p, r in map(json.loads, (BASE / "aligned/wheel.jsonl").read_text().splitlines())
    }
    assert len(cols) == 405
    lookup = {frozenset(e): j for j, e in enumerate(EDGES)}
    # Two simultaneous reflections of the marked quadrilateral.
    maps = []
    for x, y in product((0, 1), repeat=2):
        a, b = [(1, 3, 8), (7, 6, 2)]
        pairs = [a, b]
        refl = lambda k, j: pairs[k ^ x][2 - j if y else j]
        vm = {u: refl(k, j) for k, t in enumerate(pairs) for j, u in enumerate(t)}
        maps.append(tuple(lookup[frozenset((vm[u], vm[v]))] for u, v in EDGES))
    poles = {}
    for p, t in cols.items():
        for m in maps:
            q = tuple(p[j] for j in m)
            if q in poles:
                assert poles[q] == t
            poles[q] = t
    U, level, polys = two.build(383, chart=two.geometry)
    assert level == 6 and len(U) == 75
    total = defaultdict(Counter)
    hist = Counter()
    powers = set()
    for key, f in polys.items():
        for p, v in f.terms():
            powers.add(p)
            q = tuple(2 * int(t) + (5 if j < 2 else 2) for j, t in enumerate(p))
            r, _, h, g = data(q, 13)
            assert h >= 0 and max(r) <= 11 and min(g) > 0 and sum(r) - 2 * h <= 36
            hist[h] += 1
            for j, c in poles[q].items():
                total[key][j] += int(v) * c
    return total, dict(diagonals=dict(sorted(hist.items())), powers=len(powers))


@cache
def lead(a, b):
    # Dirichlet moment of x^(a+1/2) h^b for x,h >= 0, x+h <= 1.
    return S.Rational(factorial(b), prod(S.Rational(3, 2) + a + j for j in range(b + 2)))


@cache
def tail(split, i, j):
    if split:
        return S.Rational(-1, 8 * (i + 1) * (j + 1))
    return S.Rational(3, 8 * (i + j + 2) * (j + 1))


def moments(table):
    x, h, m, n, X, H, v, w = S.symbols("x h m n X H v w")
    z = x * (m - n)
    y = h + x * n
    a = C * X * (v - w)
    b = -H + X * (D * (v - w) - w)
    vars = (x, h, m, n, X, H, v, w)
    data = {}
    for (i, j, k), period in table.items():
        assert j >= 1
        integrand = -(m - n) * (v - w) * z**i * a ** (j - 1) * (z * b - y * a) ** k / 8
        data[i, j, k] = S.Poly(integrand, *vars).terms()
    local = json.loads((BASE / "aligned-currents/local.json").read_text())
    results = {}
    for graph in range(383, 386):

        def moment(y):
            row = S.zeros(1, 3)
            for key, terms in data.items():
                val = 0
                for (p, q, i, j, r, s, k, l), f in terms:
                    f *= (
                        lead(p, q)
                        * lead(r, s)
                        * tail(graph == 385, i + y[0], j + y[1])
                        * tail(graph >= 384, k + y[2], l + y[3])
                    )
                    val += f
                for u, d in enumerate([1, 3, 5]):
                    row[u] += table[key][d] * val
            return row.applyfunc(S.expand)

        rows = {}
        for key, expected in local["graphs"][str(graph)]["vectors"].items():
            row = moment(list(map(int, key)))
            assert list(4 * row.subs({C: 2, D: 3})) == list(map(S.Rational, expected))
            rows[key] = row
        main, m, n, v, w, mv, mw, nv, nw = [
            rows[key]
            for key in ["0000", "1000", "0100", "0010", "0001", "1010", "1001", "0110", "0101"]
        ]
        if graph == 383:
            r, t = v + m, 5 * w + m - 6 * mv - 6 * mw
        elif graph == 384:
            r, t = 5 * v - 6 * mv, 5 * w - 6 * mw
        else:
            r, t = mv, mw + nv + nw
        witness = S.factor(main.col_join(r).col_join(t).det())
        factor = C**4 if graph == 384 else C**2 * (C**2 + 1)
        const = S.cancel(witness / factor)
        assert const.is_Rational and const
        results[graph] = str(witness)
    return results


def shifted(shifts):
    import hashlib

    U, level, polys = two.build(383, chart=two.geometry)
    raw = runpy.run_path(str(HERE / "2026-12-13-aligned.py"))
    env = raw["summand"].__globals__
    t = raw["t"]
    gamma = raw["gamma"]
    powers = {
        tuple(2 * int(t) + (5 if j < 2 else 2) for j, t in enumerate(m))
        for f in polys.values()
        for m, v in f.terms()
    }
    assert len(powers) == 1499
    margin = Counter()
    for i in range(1, 511):
        slots = tuple(j for j in range(9) if i >> j & 1)
        g = nx.Graph([EDGES[j] for j in slots])
        h = len(slots) - len(g) + nx.number_connected_components(g)
        gap = min(sum(v[j] for j in slots) for v in powers) - 13 * h
        assert gap > 0
        margin[gap] += 1
    maps = two.automorphisms(383)
    vals = {min(tuple(v[j] + b[j] for j in m) for m in maps) for v in powers for b in shifts}
    assert len(vals) == 3357
    neg = next(b for b in shifts if min(data(b, 2)[0]) < 0)
    seed = min(powers, key=lambda v: (min(data(v, 13)[0]), v))
    for k in (3, 6):
        vals.add(tuple(a + k * b for a, b in zip(seed, neg)))
    largest = next(b for b in shifts if data(b, 2)[2] == 2)
    seed = (11, 11, 2, 2, 2, 2, 8, 6, 8)
    vals.add(tuple(a + 6 * b for a, b in zip(seed, largest)))
    counts = Counter()
    stats = Counter()
    sha = hashlib.sha256()
    N = None
    for p in sorted(vals, key=lambda p: (sum(p), p)):
        if N is None or sum(p) != 4 * N:
            N = sum(p) // 4
            nu = fmpq(N - 2, 2)
            env["nu"] = nu
            env["dim"] = 2 * t * prod(t + j - nu for j in range(1, N - 2)) / factorial(N - 2)
            env["transfer"].cache_clear()
        r, ell, H, g = data(p, N)
        ds = [(N - 2 - b) // 2 for b in r]
        u, v, terms = raw["summand"](ds, ell, H)
        assert all(not u(fmpq(i, 2)) and v(fmpq(i, 2)) for i in range(1, N - 2, 2))
        assert v.degree() - u.degree() >= 3 * N + 1 + 2 * H - sum(r)
        c = 8 * prod(map(gamma, p)) / prod(map(gamma, r))
        expected = {j: Fraction(str(z * c)) for j, z in raw["residues"](u, v, stats).items()}
        actual = scalar.period(p)
        assert [expected.get(j, 0) for j in (1, 3, 5)] == list(actual)
        counts[N] += 1
        stats["summands"] += terms
        stats["least_rim"] = min(stats["least_rim"], min(r))
        stats["largest_diagonal"] = max(stats["largest_diagonal"], H)
        sha.update((str(p) + str(actual) + "\n").encode())
    assert stats["highest_pole"] <= 7
    return dict(
        by_dimension=dict(counts),
        subset_minima=dict(sorted(margin.items())),
        stats=dict(stats),
        digest=sha.hexdigest(),
    )


def check_first(shifts):
    # Three oriented paths span the four balanced charges on the square.
    path_pairs = [(1, 2), (8, 1), (7, 2)]
    U, level, polys = two.build(383, chart=two.geometry)
    orients = tuple(two.automorphisms(383))

    def canonical(v):
        return min(tuple(v[j] for j in m) for m in orients)

    def paths(removed):
        g = nx.Graph([e for j, e in enumerate(EDGES) if j not in removed])
        assert nx.is_tree(g)
        out = []
        for a, b in path_pairs:
            vertices = nx.shortest_path(g, a, b)
            walk = set(zip(vertices, vertices[1:]))
            out.append([int(e in walk) - int(e[::-1] in walk) for e in EDGES])
        return S.Matrix(out).T

    def slots(b):
        return {i for i, u in enumerate(b) if u}

    allshifts = [tuple([0] * 9)] + shifts
    weighted = {}
    for key, f in polys.items():
        terms = [
            (tuple(2 * int(t) + (5 if j < 2 else 2) for j, t in enumerate(m)), int(v))
            for m, v in f.terms()
        ]
        for b in allshifts + list(FACE):
            out = [Fraction() for _ in range(3)]
            for v, m in terms:
                if type(b) == int:
                    coeff = Fraction(m * v[b], 13)
                    orbit = canonical(v)
                else:
                    coeff = m
                    orbit = canonical(tuple(x + y for x, y in zip(v, b)))
                for j, w in enumerate(scalar.period(orbit)):
                    out[j] += w * coeff
            weighted[key, b] = S.Matrix([list(map(S.Rational, out))])
    single = {}
    for i in FACE:
        single[i] = paths({i, 2, 4, 6})
    signed = {i: single[i] for i in FACE}
    for b in shifts:
        signed[b] = paths(slots(b)) - sum((single[i] for i in FACE if b[i]), S.zeros(9, 3))
    checked = 0
    target = json.loads((BASE / "aligned-currents/word.json").read_text())
    assert len(weighted) == len(polys) * 48
    x, h, m, n, X, H, v, w = S.symbols("x h m n X H v w")
    z = x * (m - n)
    y = h + x * n
    a = 2 * X * (v - w)
    b = -H + X * (3 * (v - w) - w)
    var = (x, h, m, n, X, H, v, w)
    pairs = [(1, 0), (-1, 1), (2, 3), (-2, -4)]
    pos = [0] * 9
    dirs = S.Matrix([[0, 1], [z, y], [a, b]])
    for graph in range(383, 386):
        reference = target["graphs"][str(graph)]
        left = graph == 385
        right = graph >= 384

        def integrate(f):
            return sum(
                r * lead(p, q) * lead(r0, s) * tail(left, i, j) * tail(right, k, l)
                for (p, q, i, j, r0, s, k, l), r in S.Poly(f, *var).terms()
            )

        # Offsets before any flow integration. Keep both components of each current.
        core = [S.zeros(9, 3) for _ in range(2)]
        shunt = [S.zeros(2, 3) for _ in range(2)]
        bare = S.zeros(1, 3)
        for key in polys:
            i, j, k = key
            density = -(m - n) * (v - w) * z**i * a ** (j - 1) * (z * b - y * a) ** k / 2
            periods = weighted[key, tuple(pos)]
            bare += integrate(density) * periods
            for component in range(2):
                factors = S.Matrix([integrate(density * f) for f in dirs[:, component]])
                for u, mat in signed.items():
                    core[component] += (mat * factors) * weighted[key, u]
                core[component][0, :] -= factors[1] * periods
                core[component][1, :] -= factors[2] * periods
                for j, (split, l, s) in enumerate(((left, m, n), (right, v, w))):
                    r = S.Rational(1, 2) if split else S.Rational(5, 6)
                    local = (r - int(split)) * l * pairs[2 * j][component] + r * s * pairs[2 * j + 1][
                        component
                    ]
                    shunt[component][j, :] += integrate(density * local) * periods
        for component in range(2):
            current = {e: core[component][j, :] for j, e in enumerate(EDGES) if j >= 2}
            for j, (i, up, dn, terminal, split) in enumerate(
                ((8, 0, 9, 1, left), (7, 4, 5, 2, right))
            ):
                entering = core[component][j, :]
                current[i, up] = entering
                current[dn, terminal] = (
                    entering + sum(p[component] for p in pairs[2 * j : 2 * j + 2]) * bare
                )
                first = (S.Rational(1, 2) if split else S.Rational(5, 6)) * entering + shunt[
                    component
                ][j, :]
                t = 10 + 2 * j
                for route, I in (
                    ((up, t, dn) if split else (up, dn), first),
                    ((up, t + 1, dn) if split else (up, t, t + 1, dn), entering - first),
                ):
                    for a0, b0 in zip(route, route[1:]):
                        current[a0, b0] = I
                        if b0 >= 10:
                            I = I + pairs[b0 - 10][component] * bare
            assert len(current) == 19
            for edge, row in zip(reference["edges"], reference["first"][component], strict=True):
                e = tuple(edge)
                actual = current[e] if e in current else -current[e[::-1]]
                assert list(actual) == list(map(S.Rational, row)), (
                    graph,
                    e,
                    component,
                    actual,
                    row,
                )
                checked += 1
    return checked


if __name__ == "__main__":
    shifts, counts = cotrees()
    table, stats = coefficients()
    print(
        json.dumps(
            dict(
                cotrees=counts,
                support=stats,
                determinants=moments(table),
                first=check_first(shifts),
                shifted=shifted(shifts),
            ),
            indent=2,
        )
    )
