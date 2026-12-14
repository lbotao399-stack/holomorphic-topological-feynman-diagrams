"""Spanning-tree, endpoint, and real Euler checks for the full tensor on graph 195."""

from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations
from math import factorial, prod, comb
from pathlib import Path
import sys, json
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_series as Series, fmpz_mpoly_ctx

path = import_module("2026-12-13-path-bare")
base = path.prior
digest, check = base.digest, base.check
source = base.DATA[195]
edges = list(map(tuple, source["edges"]))
data = json.loads((base.BULK / "current_195.json").read_bytes())
bare = next(
    v
    for v in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
    if v["index"] == 195
)
route = bare["route"]
indices = tuple(route["target_slot"])
COLUMNS = path.COLUMNS


def numerator():
    """Change the cycle tree for the bare minor. Multiply by a tree-path enumerator."""
    sys.path.insert(0, str(base.BULK))
    from direct import SparseEngine

    tree = (0, 3, 4, 5, 6, 7, 8, 9, 11, 14, 15)
    check(tree != tuple(bare["tree"]), "Tree convention")
    bare_poly = SparseEngine(source, tree=tree)._bare
    ctx = fmpz_mpoly_ctx.get(tuple(f"t{j}" for j in range(16)))
    primal = ctx.from_dict({tuple(map(int, p)): int(c) for p, c in bare_poly.terms()})
    check(
        len(primal) == bare["original"]["terms"] and primal.total_degree() == 24, "Bare"
    )
    one = {}
    counts = Counter()
    for k in combinations(range(16), 11):
        g = nx.Graph([edges[i] for i in k])
        if len(g) != 12 or not nx.is_tree(g):
            continue
        p = nx.shortest_path(g, 8, 11)
        steps = list(zip(p, p[1:]))
        direction = int((9, 10) in steps) - int((10, 9) in steps)
        counts[direction] += 1
        if direction:
            one[tuple(int(i not in k) for i in range(16))] = direction
    transfer = ctx.from_dict(one)
    marked = primal * transfer
    for f in (primal, marked):
        check(
            f.degrees()[15] == 4 and all(p[15] == 4 for p, c in f.terms()),
            "Dipole power",
        )
    return (
        (primal, marked),
        transfer,
        dict(
            tree=tree,
            tree_path_counts=sorted(counts.items()),
            bare_terms=len(primal),
            path_terms=len(transfer),
            marked_terms=len(marked),
        ),
    )


def simplex(f):
    """Moments on each full chain, retaining the applied current through compression."""
    paths = base.chart(195)[0]
    chains = sorted(paths)
    slots = [
        [edges.index(tuple(sorted((u, v)))) for u, v in zip(paths[e], paths[e][1:])]
        for e in chains
    ]
    check(sorted(sum(slots, [])) == list(range(16)), "Chain partition")
    active = [i for i, c in enumerate(slots) if len(c) > 1]
    rows = Counter()
    for p, c in f.terms():
        a = tuple(sum(int(p[j]) + 1 for j in chain) for chain in slots)
        rows[a] += Q(
            int(c) * prod(factorial(int(p[j])) for i in active for j in slots[i]),
            prod(factorial(a[i] - 1) for i in active),
        )
    return chains, {p: c for p, c in rows.items() if c}


def star(poly, rec, record):
    """Cross-multiply by one common perimeter, without performing synthetic division."""
    q = rec["q"]
    chains, rows = simplex(poly)
    check(len(rows) == record["series_terms"], "Series support")
    (c,) = route["centers"]
    adj = sorted(nx.Graph(chains)[c])
    ordinary = [e for e in chains if c not in e]
    stars = [chains.index(tuple(sorted((c, v)))) for v in adj]
    sides = list(combinations(adj, 2))
    terminal = list(map(tuple, route["edges"]))
    check(
        sorted(ordinary + sides) == terminal and len(terminal) == 12, "Simple triangle"
    )
    armids = [terminal.index(e) for e in sides]
    height = max(0, max(sum(a[i] for i in stars) - q for a in rows))

    def multiply(out, a, v, n):
        for i in range(n + 1):
            for j in range(n + 1 - i):
                b = a.copy()
                for k, s in zip(armids, (i, j, n - i - j)):
                    b[k] += s
                out[tuple(b)] += v * comb(n, i) * comb(n - i, j)

    left, right = Counter(), Counter()
    for a, v in rows.items():
        b = [0] * 12
        for e in ordinary:
            b[terminal.index(e)] = a[chains.index(e)]
        for k, (i, j) in zip(armids, combinations(stars, 2)):
            b[k] = a[i] + a[j]
        multiply(left, b, v, height + q - sum(a[i] for i in stars))
    for a, v in rec["terms"]:
        multiply(
            right, [q - a[j] for j in indices], Q(int(v), rec["denominator"]), height
        )
    check(
        all(left[k] == right[k] for k in left.keys() | right.keys()),
        "Star reconstruction",
    )
    return dict(
        series=len(rows),
        perimeter_cleared=height,
        cross_multiplied=sum(bool(c) for c in left.values()),
    )


def direct_density(polys, transfer):
    """Independent signed Jacobian by a reverse-order spanning tree in the original chart."""
    solve = base.original(195)
    inc = Matrix(base.incidence(edges, list(range(12))))
    target = Matrix([[int(v == 8 + j) for j in range(3)] for v in range(11)])
    points = []
    for l in range(2):
        values = []
        for i in range(1, 7):
            w = [
                (3 + l + j) ** 2 + i * (1 + j % 7) + (j == 15) * i * i
                for j in range(16)
            ]
            t = list(map(Q, w))
            D, y = solve(t)
            weighted = Matrix([[v / a for v in col] for col, a in zip(inc.tolist(), t)])
            lap = inc.transpose() * weighted
            U = lap.det() * prod(t)
            check(y == weighted * lap.inv() * target, "Grounded current")
            check(Q(int(transfer(*w))) / U == y[15, 0], "Path sign")
            for r, poly in enumerate(polys):
                value = Q(int(poly(*w))) * prod(t) / U ** (8 + r)
                check(value == D * y[15, 0] ** r, "Signed original")
            values.append([str(D), str(y[15, 0])])
        points.append(digest(values))
    samples = []
    for t15 in (1, 2, 5, 11, 47, 119):
        w = [Q(j * j + 3 * j + 1) for j in range(15)] + [Q(t15)]
        D, y = solve(w)
        t = y[15, 1] - y[15, 2]
        check(0 < t < 1 and D, "Regular fibre")
        # The chart form uses logarithmic resistance. Convert to d(rho).
        samples.append((t, D / (t**3 * (1 - t) ** 5), y))
    (t, vol, y), (s, _, z) = samples[:2]
    slope = (z - y) / (s - t)
    for r, v, m in samples:
        check(v == vol and m == y + (r - t) * slope, "Nonlinear fibre")
    check(all(y[15, j] == t * slope[15, j] for j in range(3)), "Direct edge")
    check(
        all(
            y[j, 1] - y[j, 2] == (t - 1) * (slope[j, 1] - slope[j, 2])
            for j in range(15)
        ),
        "Exterior dipole",
    )
    return dict(
        density_samples=12,
        density_digests=points,
        fibre_states=len(samples),
        normalized_log_volume=str(vol),
    )


def inputs(directory):
    polys, transfer, note = numerator()
    note.update(direct_density(polys, transfer))
    path.edge_match("paired_unit", tuple(map(tuple, route["edges"])), indices)
    check(source["S0"] == [8, 9, 10, 11] and edges[15] == (9, 10), "Frame")
    checks = []
    for n, record in enumerate(data["integrations"]):
        rec = json.loads((directory / f"195.{n}.scalar.json").read_bytes())
        plane = json.loads((directory / f"195.{n}.plane.json").read_bytes())
        check(rec["target"] == "paired_unit" and rec["q"] == 8 + n, "Dual level")
        check(
            list(map(tuple, rec["core_edges"])) == path.CORES["paired_unit"], "Skeleton"
        )
        check(
            digest(rec) == record["scalar_sha256"]
            and digest(sorted(plane)) == record["plane_sha256"],
            "Archive",
        )
        check(
            len(plane) == record["plane_rows"]
            and len(rec["terms"]) == record["scalar_terms"],
            "Counts",
        )
        info = star(polys[n], rec, record)
        info.update(
            level=8 + n,
            plane_rows=len(plane),
            faces=base.convergence(rec["core_edges"], rec["q"], rec["terms"]),
        )
        checks.append(info)
    return dict(original=note, integrations=checks)


def space():
    """Enforce every directed edge image using the images of both source and sink."""
    rows = []
    for i in range(3):
        for v in range(12):
            row = [0] * 49
            for j, (a, b) in enumerate(edges):
                row[3 * j + i] = int(a == v) - int(b == v)
            row[48] = int(v == 11) - int(v == 8 + i)
            rows.append(row)
    labels = []
    graph = nx.Graph(edges)
    for p in nx.algorithms.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        labels.append([p[v] for v in range(8, 12)])
        check({p[9], p[10]} == {9, 10}, "Dipole orientation")
        parity = (-1) ** sum(p[i] > p[j] for i, j in combinations(range(8), 2))
        check(
            parity * prod(1 if p[x] < p[y] else -1 for x, y in edges) == 1,
            "Signed symmetry",
        )
        for j, (x, y) in enumerate(edges):
            k = edges.index(tuple(sorted((p[x], p[y]))))
            for i in range(3):
                row = [0] * 49
                if p[8 + i] != 11:
                    row[3 * k + p[8 + i] - 8] += 1
                if p[11] != 11:
                    row[3 * k + p[11] - 8] -= 1
                row[3 * j + i] += 1 if p[x] > p[y] else -1
                if any(row):
                    rows.append(row)
    rows = sorted(set(map(tuple, rows)))
    mat = Matrix(rows)
    _, rank = mat.rref()
    check(
        (len(labels), len(rows), rank)
        == (data["automorphisms"], data["equations"], data["rank"])
        == (4, 153, 46),
        "Relations",
    )
    # Add the values of the bare, first and dipole integrals as independent indeterminates.
    for j in (48, 45, 46):
        row = [int(i == j) for i in range(49)]
        if j == 46:
            row[47] = -1
        rows.append(row)
    coeff = Matrix(rows)
    rhs = Matrix(
        [[int(j == i - len(rows) + 3) for j in range(3)] for i in range(len(rows))]
    )
    sol = (coeff.transpose() * coeff).inv() * (coeff.transpose() * rhs)
    check(coeff * sol == rhs, "Inconsistent")
    check(
        sol.tolist()[46:48] == [[0, Q(1, 2), Q(1, 2)], [0, Q(1, 2), Q(-1, 2)]],
        "Edge 15",
    )
    return Matrix(sol.tolist()[:48]), dict(
        source_images=sorted(labels), equations=len(rows) - 3, rank=rank
    )


def enclosure(a):
    pairs = [sorted(t * v for t in path.bounds()[key]) for key, v in zip(COLUMNS, a)]
    return tuple(map(sum, zip(*pairs)))


def ratio(K, A):
    ka, kb = enclosure(K)
    aa, ab = enclosure(A)
    check(0 < 8 * aa < 8 * ab < 3 * ka < 3 * kb, "Tilt bounds")
    lo, hi = 8 * aa / (3 * kb), 8 * ab / (3 * ka)
    unit = 10**32
    cell = int(lo * unit)
    check(cell < lo * unit and hi * unit < cell + 1, "Ratio precision")
    return str(cell)


def signs(row):
    # Bilinear functions on the unit square in rho and 8A/(3K).
    k, a, d = row
    corners = [k, k, k + d, k + a + d]
    if all(v == 0 for v in corners):
        return 0
    check(min(corners) >= 0 or max(corners) <= 0, "Sign changes")
    return 1 if max(corners) > 0 else -1


def weighted():
    R, info = space()
    K, A = ([Q(r["channels"].get(k, 0)) for k in COLUMNS] for r in data["integrations"])

    def matrices(m):
        return R * Matrix(
            [
                [v * Q(m + 8, 8) for v in K],
                [v * Q(m + 3, 3) for v in A],
                [v * Q(m + 3, 8) for v in K],
            ]
        )

    intercept = matrices(0)
    slope = matrices(1) - intercept
    values = [signs(row) for row in R.tolist()]
    check(values == data["first_checks"]["signs"], "Initial signs")
    check(
        Matrix([K, A]).rank()
        == intercept.rank()
        == data["first_checks"]["row_rank"]
        == 2,
        "Coefficient rank",
    )

    def moments(m):
        # Independent beta normalization after the other steps use affine coordinates.
        ratio = Q(factorial(m + 2) * factorial(8), factorial(2) * factorial(m + 8))
        entries = (ratio * (intercept + m * slope)).tolist()
        labels = [{k: str(c) for k, c in zip(COLUMNS, row) if c} for row in entries]
        return [labels[j : j + 3] for j in range(0, 48, 3)]

    checks = {m: digest(moments(int(m))) for m in data["moment_sha256"]}
    check(
        checks == data["moment_sha256"]
        and moments(0) == data["first_current_coefficients"],
        "Moments",
    )
    info.update(
        tilted_signs=Counter(values),
        ratio_floor_at_10_32=ratio(K, A),
        rational_rows=[[str(x) for x in r] for r in R.tolist()],
        moments=sorted(map(int, checks)),
        all_affine_sha256=digest([list(map(str, r)) for r in R.tolist()]),
    )
    return info


def angular(q, rec, plane, setting):
    """Differentiate the Gegenbauer sum at fixed product, on the raw two paths."""
    x, y, L, V, F, G, K, _, _ = map(Q, setting)
    u = Series([0, 1], prec=q - 1)
    root = (x - y) * (((x + y + u) ** 2 - 4 * x * y) / (x - y) ** 2).sqrt()
    z, b = (x + y + u + root) / 2, (x + y + u - root) / 2
    constants = [None, -V, (F - L * V) / 2]
    constants.extend([(G + L * constants[-1]) / 2])
    constants.extend([(K + 3 * L * constants[3] - L**2 * constants[2] / 2) / 6, Q(19)])

    def polylogs(z, hol):
        seq = [z / (1 - z)]
        for j in range(1, 6):
            seq.append(
                (seq[-1] * z.derivative() / z).integral() + (constants[j] if hol else 0)
            )
        return seq

    left, right = polylogs(z, True), polylogs(b, False)

    @cache
    def shifted(h, n):
        def one(z, sequence):
            mul = z**h if h >= 0 else 1 / z ** (-h)
            return mul * (sequence[n - 1] + h * sequence[n])

        val = (one(z, left) - one(b, right)) / root
        check(val.prec == q - 1, "Taylor order")
        return val[q - 2] * factorial(q - 2)

    @cache
    def path_value(a, b, c, d, e):
        # The three intervals are read starting at the moving endpoint.
        poles = []
        last = 0
        for exponent, other in ((c, e), (b, d), (a, 0)):
            poles.extend(range(last + exponent - (q - 1), last + 1))
            last += exponent + other - q
        check(max(poles) - min(poles) < q - 1, "Mellin strip")
        terms = {}
        for n, k in Counter(poles).items():
            laurent = Series([1], prec=3)
            for v in poles:
                if v != n:
                    laurent /= Series([n - v, 1], prec=3)
            for j in range(k):
                if laurent[j]:
                    terms[n, k - j] = laurent[j]
        ans = Q(0)
        for (p, i), cp in terms.items():
            for (r, j), cr in terms.items():
                for h in range(i):
                    n = i + j - 1 - h
                    ans += (
                        cp
                        * cr
                        * (-1) ** (len(poles) + j)
                        * (x * y) ** (-p)
                        * (-L) ** h
                        * comb(n - 1, j - 1)
                        * shifted(p - r, n)
                        / factorial(h)
                    )
        return ans

    beta = (1 - x) * (1 - y)
    v = Q(0)
    order = (5, 4, 6, 0, 1, 8, 7, 9, 2, 3, 10, 11)
    for a, c in rec["terms"]:
        p = [q - a[j] for j in order]
        gamma = prod(
            factorial(q - 1 - h if j in (0, 1, 2, 5, 6, 7) else h - 1)
            for j, h in enumerate(p)
        )
        v += int(c) * gamma * path_value(*p[:5]) * path_value(*p[5:10]) / beta ** p[10]
    v *= Q((-((x - y) ** 2)) ** (q - 1), factorial(2 * q - 2) * rec["denominator"])
    letters = dict(G=G, K=K)
    actual = sum(
        Q(c)
        * x**i
        * (x - 1) ** j
        * y**a
        * (y - 1) ** d
        / (x - y) ** r
        * F**n
        * L**s
        * V**t
        * prod(letters[l] for l in f)
        for i, j, a, d, r, n, s, t, f, c in plane
    )
    check(v == actual, (q, setting, v, actual))
    return str(actual)


def verify(directory):
    result = inputs(directory)
    result["tensor"] = weighted()
    bank = base.calibrate()
    for n, record in enumerate(data["integrations"]):
        rec = json.loads((directory / f"195.{n}.scalar.json").read_bytes())
        plane = json.loads((directory / f"195.{n}.plane.json").read_bytes())
        formal = [angular(8 + n, rec, plane, s) for s in path.SETTINGS]
        print("level", 8 + n, "formal values", formal, file=sys.stderr, flush=True)
        period = path.euler(bank, plane, dict(index=195, channels=record["channels"]))
        result["integrations"][n].update(plane_values=formal, real_euler=period)
    return result


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), sort_keys=True, indent=1))
