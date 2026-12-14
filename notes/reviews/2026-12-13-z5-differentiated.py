"""Direct chart reconstruction of the integration-by-parts kernels on edge 15."""

from importlib import import_module
from itertools import product, combinations
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix
from math import prod
import json, sys
import networkx as nx

g = import_module("2026-12-13-z5-general")
m = g.m
path, base = m.path, m.base
check, digest, quadrature, routes = m.check, m.digest, m.quadrature, m.routes


def selected(index):
    a, b = base.DATA[index]["edges"][15]
    assert (a, b) in ((9, 10), (10, 11))
    i, j = [k for k in range(3) if k != a - 8]
    return [str(i) + str(i), str(i) + str(j), str(j) + str(j)]


def inverse(index, times):
    selected_slots = selected(index)
    A, B = [v - 8 for v in base.DATA[index]["edges"][15]]
    solve = base.original(index)
    paths, direct, sides, mult = path.chart(index, routes[index])
    original = list(map(tuple, base.DATA[index]["edges"]))
    pairs = sorted(e for e in mult if mult[e] == 2)
    totals = dict(zip(sorted(mult), map(Q, times), strict=True))
    chains = [k for k, p in paths.items() if len(p) > 2]
    rule = [(a[0], w) for a, w in quadrature(1)]
    interval = [Q(j, 8) for j in range(1, 8)]
    V = Matrix([[t**j for t in interval] for j in range(7)])
    w = V.solve(Matrix([[Q(1, j + 1)] for j in range(7)]))
    split = [((x, 1 - x), w[j, 0]) for j, x in enumerate(interval)]
    series = []
    for nodes in product(
        *((split if len(paths[e]) == 3 else quadrature(2)) for e in chains)
    ):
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
    value = {s: Q(0) for s in selected_slots}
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
            rho = Y[15, A] - (Y[15, B] if B < 3 else 0)
            for s in value:
                u, v = map(int, s)
                energy = sum(r * Y[i, u] * Y[i, v] for i, r in enumerate(t))
                multiplier = (
                    8 * Y[15, u] * Y[15, v] + (4 - 8 * rho) * energy / t[15]
                ) / 9
                value[s] += weight * w * D * multiplier
            calls += 1
    return value, calls


def verify_scalar(
    folder,
    index,
):
    route = routes[index]
    T = path.CORES["Z5"]
    charts = [inverse(index, times[:10]) for times in path.POINTS]

    def compare(times, rec):
        R = [None] * 10
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = Matrix(base.incidence(T, list(range(6))))
        scaled = Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**9

    tests = []
    for n in range(3, 6):
        for S in combinations(range(6), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and nx.is_connected(nx.Graph(T).subgraph(S)):
                tests.append((edges, 9 * (len(edges) - n + 1)))
    out = []
    for s in selected(index):
        rec = json.loads((folder / f"{s}.scalar.json").read_bytes())
        meta = json.loads((folder / f"{s}.meta.json").read_bytes())
        check(rec["q"] == 9 and list(map(tuple, rec["core_edges"])) == T, "Skeleton")
        assert (
            len(rec["terms"]) == meta["scalar_terms"]
            and digest(rec) == meta["scalar_sha256"]
        )
        assert all(sum(a) == 45 and 0 < min(a) <= max(a) < 9 for a, _ in rec["terms"])
        margin = min(
            sum(a[i] for i in edges) - bound
            for edges, bound in tests
            for a, _ in rec["terms"]
        )
        assert margin > 0
        vals = [compare(t, rec) for t in path.POINTS]
        assert vals == [v[s] for v, n in charts], (s, vals, [v[s] for v, n in charts])
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=margin,
                terms=len(rec["terms"]),
                digest=digest(rec),
            )
        )
    return dict(
        index=index, solves=sum(c for v, c in charts), cuts=len(tests), slots=out
    )


def verify(index, f, bank):
    return dict(
        chart=verify_scalar(f, index),
        planes=[m.verify_one(f, s, bank) for s in selected(index)],
    )


def check_data(index, d):
    record = json.loads((base.BULK / f"squares_{index}.json").read_bytes())
    assert record["index"] == d["chart"]["index"] == index
    values = [w for w in record["integrals"] if w["q"] == 9]
    for slot, scalar, plane, entry in zip(
        selected(index), d["chart"]["slots"], d["planes"], values, strict=True
    ):
        assert entry["slot"] == scalar["slot"] == plane["slot"] == slot
        assert (
            entry["scalar_sha256"] == scalar["digest"]
            and entry["scalar_terms"] == scalar["terms"]
        )
        assert (
            entry["plane_sha256"] == plane["digest"]
            and entry["plane_rows"] == plane["rows"]
        )
        assert entry["channels"] == plane["euler"]["channels"]
        assert entry["diagonal_terms"] == 0
    return d


if __name__ == "__main__":
    bank = base.calibrate()
    root = Path(sys.argv[1])
    print(
        json.dumps(
            [
                check_data(i, verify(i, root / f"htfsq{i}", bank))
                for i in (82, 90, 96, 127)
            ],
            indent=1,
        )
    )
