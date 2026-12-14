"""Independent second response at graph 82 from original edge currents and Euler relations."""

from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations, product
from math import comb, prod, factorial
from pathlib import Path
import json, sys
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_series as Series

g = import_module("2026-12-13-z5-general")
m = g.m
base, path = m.base, m.path
check, digest = base.check, base.digest
routes = m.routes


def inverse(times):
    index = 82
    solve = base.original(index)
    paths, direct, sides, mult = path.chart(index, routes[index])
    original = list(map(tuple, base.DATA[index]["edges"]))
    pairs = sorted(e for e in mult if mult[e] == 2)
    totals = dict(zip(sorted(mult), map(Q, times), strict=True))
    chains = [k for k, p in paths.items() if len(p) > 2]
    assert paths[4, 7] == (4, 9, 10, 7)
    rule = [(a[0], w) for a, w in m.quadrature(1)]

    def series_rule(e):
        if e == (4, 7):
            return [((Q(1, 3),) * 3, Q(3**6, 56))]
        return m.quadrature(1)

    series = []
    for nodes in product(*(series_rule(e) for e in chains)):
        frac = {j: Q(1) for j in original}
        for e, (fractions, w) in zip(chains, nodes):
            for a, b, x in zip(paths[e], paths[e][1:], fractions):
                frac[tuple(sorted((a, b)))] = x
        series.append(
            (
                [frac[e] for e in original],
                prod(w for _, w in nodes) / prod(frac.values()),
            )
        )
    value = Q(0)
    calls = 0
    for assigned in product(rule, repeat=len(pairs)):
        supply = {e: [r] for e, r in totals.items()}
        weight = Q(1)
        for e, (u, a) in zip(pairs, assigned):
            r = totals[e]
            supply[e] = [r / u, r / (1 - u)]
            weight *= a / (u * (1 - u))
        parent = {e: supply[e].pop() for e in direct}
        for v, es in sides.items():
            r = base.inverse_star(*(supply[e].pop() for e in es))
            for w, x in zip(sorted(set(sum(es, ()))), r, strict=True):
                parent[tuple(sorted((v, w)))] = x
        check(not any(supply.values()), "Unused side")
        res = {}
        for e, p in paths.items():
            for a, b in zip(p, p[1:]):
                res[tuple(sorted((a, b)))] = parent[e]
        lengths = [res[e] for e in original]
        for f, w in series:
            t = [a * b for a, b in zip(lengths, f)]
            D, Y = solve(t)
            value += weight * w * D * (Y[1, 1] - Y[1, 2]) ** 2
            calls += 1
    return value, calls


def verify(rec):
    route = routes[82]
    T = path.CORES["Z5"]
    charts = [inverse(t[:10]) for t in path.POINTS]

    def compare(times, rec):
        R = [None] * 10
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = Matrix(base.incidence(T, list(range(6))))
        scaled = Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**10

    tests = []
    for n in range(3, 6):
        for S in combinations(range(6), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and nx.is_connected(nx.Graph(T).subgraph(S)):
                tests.append((edges, 10 * (len(edges) - n + 1)))
    assert rec["q"] == 10 and list(map(tuple, rec["core_edges"])) == T
    assert all(sum(a) == 50 and min(a) > 0 and max(a) < 10 for a, c in rec["terms"])
    margin = min(sum(a[j] for j in E) - k for E, k in tests for a, c in rec["terms"])
    assert margin > 0
    values = [compare(t, rec) for t in path.POINTS]
    assert values == [v for v, _ in charts], (values, charts)
    return dict(
        terms=len(rec["terms"]),
        digest=digest(rec),
        margin=margin,
        charts=list(map(str, values)),
        solves=[n for v, n in charts],
    )


def angular(rec, rows, setting):
    q = 10
    x, y, X, Y, F, G, K = map(Q, setting[:7])
    step = Series([0, 1], prec=q - 1)
    W = (x - y) * (((x + y + step) ** 2 - 4 * x * y) / (x - y) ** 2).sqrt()
    z, b = (x + y + step + W) / 2, (x + y + step - W) / 2
    val = [None, -Y, (F - X * Y) / 2]
    val.append((G + X * val[2]) / 2)
    val.append((K + 3 * X * val[3] - X**2 * val[2] / 2) / 6)
    val.append(Q(31))

    def expand(t, initial):
        derivatives = [t / (1 - t)]
        for a in range(1, 6):
            derivatives.append(
                (derivatives[-1] * t.derivative() / t).integral() + initial * val[a]
            )
        return derivatives

    Z, Bjet = expand(z, 1), expand(b, 0)

    @cache
    def shifted(h, n):
        def one(t, poly):
            return (t**h if h >= 0 else 1 / t ** (-h)) * (poly[n - 1] + h * poly[n])

        return ((one(z, Z) - one(b, Bjet)) / W)[q - 2] * factorial(q - 2)

    @cache
    def mellin(segments):
        rad = 0
        poles = []
        for e, a in segments:
            poles.extend(range(rad + e - q + 1, rad + 1))
            rad += e + a - q
        assert max(poles) - min(poles) < q - 1
        fractions = []
        for t, n in Counter(poles).items():
            coeff = Series([1], prec=n)
            for r in poles:
                if r != t:
                    coeff /= Series([t - r, 1], prec=n)
            fractions.extend((t, n - k, coeff[k]) for k in range(n) if coeff[k])
        total = Q(0)
        for (p, i, c), (r, j, d) in product(fractions, repeat=2):
            for h in range(i):
                n = i + j - h - 1
                total += (
                    c
                    * d
                    * (-1) ** (len(poles) + j)
                    * (x * y) ** (-p)
                    * (-X) ** h
                    * comb(n - 1, j - 1)
                    * shifted(p - r, n)
                    / factorial(h)
                )
        return total

    total = Q(0)
    E = (1 - x) * (1 - y)
    for a, c in rec["terms"]:
        p = [q - a[j] for j in path.LAYOUT["Z5"][0]]
        A, B, C, U, V, d, e, f, w, k = p
        gamma = prod(
            factorial(q - 1 - h if j in (0, 1, 2, 6, 7) else h - 1)
            for j, h in enumerate(p)
        )
        total += (
            c
            * gamma
            * mellin(((C, V), (B, U), (A, 0)))
            * mellin(((f, d), (e, 0)))
            / E**w
        )
    norm = Q(-((x - y) ** 18), factorial(18) * rec["denominator"])
    actual = sum(
        Q(c)
        * x**i
        * (x - 1) ** j
        * y**a
        * (y - 1) ** d
        / (x - y) ** r
        * F**n
        * X**s
        * Y**t
        * prod(dict(G=G, K=K)[l] for l in f)
        for i, j, a, d, r, n, s, t, f, c in rows
    )
    assert actual == total * norm, (str(actual), str(total * norm))
    return str(actual)


def main(f):
    rec = json.loads((f / "1.scalar.json").read_bytes())
    plane = json.loads((f / "1.plane.json").read_bytes())
    value = json.loads((f / "1.done.json").read_bytes())["channels"]
    raw = verify(rec)
    values = [angular(rec, plane, p) for p in path.SETTINGS]
    answer = path.euler(base.calibrate(), plane, dict(index=82, channels=value))
    d = g.load(82)
    rows = [g.vector(d["bare"])]
    for j in (0, 1, 3):
        _, a, b = map(g.vector, d["currents"][j])
        rows.append([x - y for x, y in zip(a, b)])
    rows.append(g.vector(value))
    primitive = Matrix([g.primitive(t) for t in rows])
    assert primitive.det()
    return dict(
        raw=raw,
        rows=len(plane),
        digest=digest(sorted(plane)),
        angular=values,
        euler=answer,
        determinant=str(primitive.det()),
    )


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=1))
