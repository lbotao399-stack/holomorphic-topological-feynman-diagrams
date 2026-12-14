"""Direct chart reconstruction of the integration-by-parts kernels on the radial pair at site 9."""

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


def solve_radial(index):
    edges = tuple(map(tuple, base.DATA[index]["edges"]))
    assert edges[6] == (2, 9) and edges[10] == (5, 9)
    inc = base.incidence(edges, list(range(12)))
    selection = []
    for j in range(16):
        if Matrix([inc[k] for k in selection + [j]]).rank() > len(selection):
            selection.append(j)
    chords = [e for e in range(16) if e not in selection]
    inv = Matrix([inc[e] for e in selection]).inv()
    coefficients = -Matrix([inc[e] for e in chords]) * inv
    cycles = [
        [
            int(c == e) if e in chords else int(coefficients[r, selection.index(e)])
            for e in range(16)
        ]
        for r, c in enumerate(chords)
    ]
    if Matrix(Matrix(inc).transpose().tolist() + cycles).det() < 0:
        cycles[0] = [-x for x in cycles[0]]
    C = Matrix(cycles)
    assert C * Matrix(inc) == Matrix(5, 11)
    initial = Matrix(
        [
            [inv[8 + a, selection.index(j)] if j in selection else 0 for a in range(3)]
            for j in range(16)
        ]
    )
    column = Matrix([[r[6]] for r in cycles])
    assert all(r[6] == -r[10] for r in cycles)

    def evaluate(t):
        metric = Matrix([[x * t[j] for j, x in enumerate(row)] for row in cycles])
        U = metric * C.transpose()
        iU = U.inv()
        T = C.transpose() * iU
        Y = initial - T * (metric * initial)
        R = t[6] + t[10]
        correction = T * column
        L = correction[6, 0]
        Z = correction * Matrix(
            [[(t[10] * Y[10, a] - t[6] * Y[6, a]) / R for a in range(3)]]
        )

        def V(y):
            return Matrix(
                [
                    [row[j] * y[j, a] for j in range(15)]
                    for a in range(3)
                    for row in cycles
                ]
            )

        W = V(Y)
        w = W.det()
        factor = -prod(t[:-1]) / U.det() ** 3
        Z = V(Z)
        if w:
            G = Z * W.inv()
            slope = w * sum(G[i, i] for i in range(15))
        else:
            slope = 0
            for j in range(15):
                q = W.tolist()
                q[j] = Z.tolist()[j]
                slope += Matrix(q).det()
        D = factor * w
        dD = factor * (slope + w * (2 / R - 3 * L))
        return D, Y, dD

    return evaluate


def selected(index):
    assert index == 116
    return ["00", "02", "22"]


def inverse(index, times):
    selected_slots = selected(index)

    solve = solve_radial(index)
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
            D, Y, dD = solve(t)
            for s in value:
                u, v = map(int, s)
                energy = sum(r * Y[i, u] * Y[i, v] for i, r in enumerate(t))
                multiplier = (
                    8 * D * Y[6, u] * Y[6, v] - (dD - D / (t[6] + t[10])) * energy
                ) / 9
                value[s] += weight * w * multiplier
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


u = import_module("2026-12-13-z5-extra")
slots = [15, 16, 17, 21, 22, 23, 39, 40, 41, 42, 43, 44, 45, 46, 47]


def first_check(chart, planes):
    data = g.load(116)
    K = g.vector(
        next(
            row["channels"]
            for row in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
            if row["index"] == 116
        )
    )
    assert K == g.vector(data["bare"])
    assert chart["index"] == 116
    E = base.DATA[116]["edges"]
    equations = []
    rhs = []
    for i, j in product(range(11), range(3)):
        equations.append(
            [(int(a == i) - int(b == i)) * int(q == j) for a, b in E for q in range(3)]
        )
        rhs.append([int(i == 8 + j) * v for v in K])
    for j, c, r, h in zip(
        slots, chart["slots"], data["integrals"], planes, strict=True
    ):
        assert j == r["slot"] == c["slot"] == h["slot"]
        assert c["digest"] == r["scalar_sha256"] and h["digest"] == r["plane_sha256"]
        assert h["euler"]["channels"] == r["channels"]
        equations.append([int(k == j) for k in range(48)])
        rhs.append(g.vector(r["channels"]))
    Y = Matrix(equations).solve(Matrix(rhs))
    assert Y == Matrix([g.vector(c) for e in data["currents"] for c in e])
    b = m.path.bounds()
    signs = []
    for row in Y.tolist():
        lo, hi = [
            sum(op(z * x for x in b[k]) for k, z in zip(g.channels, row))
            for op in [min, max]
        ]
        assert lo * hi > 0 or lo == hi == 0
        signs.append(int(lo > 0) - int(hi < 0))
    assert signs == data["checks"]["signs"]
    return dict(
        chart=chart,
        planes=planes,
        det=int(Matrix(equations).det()),
        rank=Y.rank(),
        signs=[signs.count(s) for s in [1, -1, 0]],
    )


def geometry(rows):
    i = 116
    data = g.load(i)
    K = g.vector(data["bare"])

    def trim(c):
        v = g.vector(c)
        return [K[0] * v[j] - K[j] * v[0] for j in range(1, 5)]

    A = []
    basis = []
    for j in reversed(range(16)):
        r = u.geom.primitive(x for b in data["currents"][j] for x in trim(b))
        if Matrix(A + [r]).rank() > len(A):
            A.append(r)
            basis.append(j)
    assert len(A) == 5
    assert Matrix(u.geom.minors(A, 3, 4)).rank() == 10
    pencil = g.pencil(data)[0]
    f, w = g.isolate([pencil[j] for j in basis])
    fact = g.classify(f)
    real = g.sturm(f)
    L = []
    z = [0] * 4
    for r in A:
        L.extend((r[:4] + r[8:] + z, z + r[:4] + r[8:]))
    q = [trim(r["channels"]) for r in rows]
    L.append(u.geom.primitive(q[0] + [2 * x for x in q[1]] + q[2]))
    return dict(basis=basis, factors=fact, real=real, minor=u.first_minor(L))


def final(first, chart, planes):
    data = json.loads((base.BULK / "radial_116.json").read_bytes())
    rows = data["rows"]
    for s, w, p, r in zip(selected(116), chart["slots"], planes, rows, strict=True):
        assert w["slot"] == s == p["slot"] == r["slot"]
        assert w["digest"] == r["scalar_sha256"] and w["terms"] == r["scalar_terms"]
        assert (
            p["digest"] == r["plane_sha256"] and p["euler"]["channels"] == r["channels"]
        )
        assert not r["diagonal_terms"]
    return dict(first=first, chart=chart, planes=planes, geometry=geometry(rows))


def run(root):
    f = root / "htf116"
    q = root / "htfrad116"
    bank = base.calibrate()
    first = first_check(
        m.verify_scalar(f, 116, slots), [m.verify_one(f, j, bank) for j in slots]
    )
    return final(
        first, verify_scalar(q, 116), [m.verify_one(q, j, bank) for j in selected(116)]
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
