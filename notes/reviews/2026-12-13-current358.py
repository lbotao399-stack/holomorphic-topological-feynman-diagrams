"""Direct solved currents and gamma-cancelled shifts for the 358 mark."""

from collections import Counter
from importlib import import_module
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import sys, json
from flint import fmpq as Q, fmpq_mat as Matrix

signed = import_module("2026-12-13-wagner-signed")
base = signed.base
first = base.first
check = base.check
digest = base.digest


def inverse(rec):
    """Original integral at two grounded charts, using the degree-five rules."""
    edges = tuple(map(tuple, rec["core_edges"]))
    inc = Matrix(first.incidence(edges, [1, 2, 3, 4, 5, 7]))
    solve = first.original(358)
    tri, _ = first.rules()
    output = []
    count = 0
    for sample in base.TIMES:
        t = list(map(Q, sample))
        weighted = Matrix([[a / r for a in line] for r, line in zip(t, inc.tolist())])
        gram = inc.transpose() * weighted
        U = gram.det() * prod(t)
        loads = Matrix([[0], [0], [1], [0], [-1]])
        flow = weighted * gram.inv() * loads
        transfer = flow[7, 0] + flow[11, 0]
        a, b, c = first.inverse_star(t[0], t[1], t[4])
        h, j, k = first.inverse_star(t[6], t[7], t[11])
        bare = marked = Q(0)
        for (u, v, s), (x, y, z) in product(tri, tri):
            e = [
                a,
                b,
                c,
                t[2],
                t[3],
                h,
                t[5] * (1 - u),
                t[9],
                t[8] * (1 - x),
                t[10],
                t[5] * v,
                j,
                t[8] * y,
                k,
                t[5] * (u - v),
                t[8] * (x - y),
            ]
            density, ys = solve(e)
            count += 1
            jac = (1 - u) * (u - v) * v * (1 - x) * (x - y) * y
            check(ys[13, 2] == (x - y) * transfer, "Original star readout")
            bare += density * s * z / jac
            marked += density * s * z * ys[13, 2] / jac
        powers = [[r**d for d in range(8)] for r in t]
        test = sum(
            int(c) * prod(vals[j] for vals, j in zip(powers, alpha))
            for alpha, c in rec["terms"]
        ) / (rec["denominator"] * U**8)
        check(
            bare == test and 7 * marked == 5 * bare * transfer,
            "Volume and marked integral",
        )
        output.append(list(map(str, [bare, marked, transfer])))
    return dict(samples=output, solves=count)


def labels(edges):
    """Build polarizations from the measured terminal star and the unit source pair."""
    for j in (2, 5):
        x = edges.index((j, 7))
        for a, b, s in ((j, 5, 1), (7, 3, 1), (j, 3, -1), (7, 5, -1)):
            if a != b:
                yield x, edges.index(tuple(sorted((a, b)))), s


def shifts(row, rec):
    import current_358

    edges = list(map(tuple, rec["core_edges"]))
    labels0 = list(labels(edges))
    chart = ((1, 2, 7), 4, 3, 5)
    proof = {}
    observed = current_358.rows(rec, chart, proof)
    table = Counter()
    low = 16
    terms = deleted = 0
    gamma = [factorial(i) for i in range(8)]
    summaries = []
    for x, y, sign in labels0:
        group_counts = []
        for missing in (False, True):
            count = 0
            for a, value in rec["terms"]:
                if (x != y and a[y] == 7) != missing:
                    continue
                count += 1
                deleted += int(missing)
                terms += 1
                z, w = next(observed)
                p = [8 - j for j in a]
                predicted = sign * value * p[x] * prod(gamma[k - 1] for k in p)
                check(predicted == w, ("Gamma", x, y, a))
                p[x] += 1
                p[y] -= 1
                check(min(p) >= 0 and max(p) < 8 and (0 in p) == missing, "Powers")
                M = [[0] * 8 for _ in range(8)]
                for (u, v), link in zip(edges, p):
                    M[u][v] = M[v][u] = link
                for j in (1, 2, 3, 4, 5, 7):
                    M[0][j] = M[j][0] = 16 - sum(M[j])
                hubs = (1, 2, 7, 0)
                l, r, c = (tuple(M[j][k] for k in hubs) for j in (3, 5, 4))
                d = tuple(M[j][k] for j, k in combinations(hubs, 2))
                key = (l, r, c, d, M[3][5])
                check(z == key, "All position exponents")
                low = min(low, base.full_condition(*key))
                table[key] += predicted * 5
            group_counts.append(count)
        summaries.append([x, y, sign, *group_counts])
    check(
        next(observed, None) is None and terms == 180600 and low > 0,
        "Exhaustive comparison",
    )
    check(summaries == proof["shifts"], "Shift counts")
    collected = sorted([*k, v] for k, v in table.items() if v)
    check(len(table) == 103124 and len(collected) == 100383, "Collection")
    return dict(
        operations=summaries,
        records=terms,
        deleted=deleted,
        shapes=len(table),
        kept=len(collected),
        margin=low,
        digest=digest(collected),
    )


def tensor(data):
    import networkx as nx

    edges = tuple(map(tuple, first.DATA[358]["edges"]))
    g = nx.Graph(edges)
    eq = set()
    for j in range(12):
        for k in range(3):
            row = [0] * 49
            for m, (a, b) in enumerate(edges):
                row[3 * m + k] = int(j == a) - int(j == b)
            row[48] = int(j == 11) - int(j == 8 + k)
            eq.add(tuple(row))
    autos = []
    for p in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter():
        check(
            prod(1 if p[i] < p[j] else -1 for i, j in edges)
            == (-1) ** sum(p[i] > p[j] for i, j in combinations(range(8), 2)),
            "Oriented action",
        )
        autos.append([p[i] for i in range(8, 12)])
        for m, (a, b) in enumerate(edges):
            n = edges.index(tuple(sorted((p[a], p[b]))))
            for k in range(3):
                row = [0] * 49
                row[3 * m + k] = 1 if p[a] > p[b] else -1
                if p[8 + k] != 11:
                    row[3 * n + p[8 + k] - 8] += 1
                if p[11] != 11:
                    row[3 * n + p[11] - 8] -= 1
                if any(row):
                    eq.add(tuple(row))
    info = {
        "automorphisms": len(autos),
        "rank": Matrix(sorted(eq)).rank(),
        "equations": len(eq),
    }
    check(info["automorphisms"] == 8, "Automorphisms")
    # Augment by both edge-dipole equations to test their consistency.
    extra = []
    for terms in [
        [(48, 1)],
        [(41, 1)],
        [(42, 8), (43, -8), (48, -3)],
        [(47, 8), (48, -3)],
    ]:
        z = [0] * 49
        for i, c in terms:
            z[i] = c
        extra.append(z)
    matrix = Matrix(sorted(eq) + extra)
    right = Matrix(
        [[int(i == len(eq)), int(i == len(eq) + 1)] for i in range(len(eq) + 4)]
    )
    check(matrix.rank() == 49, "Remaining rank")
    L = matrix.transpose() * matrix
    lift = L.inv() * matrix.transpose() * right
    check(matrix * lift == right, "Solution")
    info.update(
        gram=str(L.det()), coefficients=[list(map(str, row)) for row in lift.tolist()]
    )
    if data is None:
        return info
    table = data["tensor"]
    check(
        all(info[k] == table[k] for k in ("equations", "rank", "automorphisms")),
        "Dimensions",
    )
    K = json.loads((base.WAGNER / "358.json").read_bytes())["channels"]

    def rows(v):
        return Matrix([[Q(x.get(k, 0)) for k in base.path.COLUMNS] for x in v])

    values = lift * rows([K, data["channels"]])
    check(
        values == rows([x for r in table["currents"] for x in r] + [table["bare"]]),
        "Tensor",
    )
    signs = []
    bounds = base.path.bounds()
    for row in values.tolist()[:48]:
        lo, hi = map(
            sum,
            zip(
                *(
                    sorted([Q(v) * x for x in bounds[k]])
                    for v, k in zip(row, base.path.COLUMNS)
                )
            ),
        )
        check(lo > 0 or hi < 0 or lo == hi == 0, "Sign")
        signs.append(int(lo > 0) - int(hi < 0))
    check(
        signs == table["checks"]["signs"]
        and values.rank() == table["checks"]["row_rank"],
        "Ranks and signs",
    )
    info.update(signs=signs, period_rank=values.rank())
    return info


def replay(arc, source):
    row, rec = json.loads(source.read_bytes())
    check(
        digest(rec) == row["scalar_sha256"]
        and rec["denominator"] == 900
        and row["index"] == 358,
        "Bare source",
    )
    info = dict(cubature=inverse(rec), shifts=shifts(row, rec))

    def get(tag):
        return json.loads((arc / f"358.{tag}.json").read_bytes())

    proof = get("wagner")
    check(
        proof["index"] == 358
        and proof["slot"] == 41
        and proof["scalar_sha256"] == digest(rec)
        and proof["denominator"] == 112 * rec["denominator"],
        "Input link",
    )
    check(
        proof["shapes"] == info["shifts"]["shapes"]
        and proof["collected"] == info["shifts"]["kept"]
        and proof["cascade"][-1]["residual"] == 0,
        "Reduction",
    )
    check(proof["shifts"] == info["shifts"]["operations"], "Operations")
    cuts, products, terminal = base.inspect(358, arc, proof)
    check(not cuts and not proof["two_point"], "No direct term")
    bank, _ = signed.cascade.calibration()
    plane = get("plane")
    check(
        not proof["integral"]["diagonal_terms"]
        and plane[: len(products)] == products
        and digest(sorted(plane)) == proof["plane_sha256"],
        "Complete plane",
    )
    one = base.integrate(products, bank, "products")
    two = base.integrate(plane[len(products) :], bank, "endpoints")
    check(two["digest"] == proof["endpoint_plane_sha256"], "Path digest")
    total = Counter()
    for piece in (one, two):
        total.update({k: Q(v) for k, v in piece["channels"].items()})
    data = json.loads((base.WAGNER / "current_358.json").read_bytes())
    check(
        {k: str(v) for k, v in total.items() if v} == proof["channels"]
        and all(data[k] == v for k, v in proof.items()),
        "Final integral",
    )
    info.update(
        terminal=terminal,
        products=one,
        endpoints=two,
        tensor=tensor(data),
    )
    return info


if __name__ == "__main__":
    print(
        json.dumps(
            replay(Path(sys.argv[1]), Path(sys.argv[2])), indent=1, sort_keys=True
        )
    )
