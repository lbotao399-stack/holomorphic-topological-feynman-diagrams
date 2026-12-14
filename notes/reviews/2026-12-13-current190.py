"""Original signed volume, grounded transfers, and independent real sums for graph 190."""

from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import gzip, json, sys
import networkx as nx
import numpy as np
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mpoly_ctx

high = import_module("2026-12-13-current195")
base, path = high.base, high.path
check, digest = base.check, base.digest
edges = tuple(map(tuple, base.DATA[190]["edges"]))
bare = next(
    x
    for x in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
    if x["index"] == 190
)
route = bare["route"]
terminal = tuple(map(tuple, route["edges"]))
order = tuple(route["target_slot"])
target = tuple(path.CORES["V7_2"])
vertices = sorted(set(sum(terminal, ())))
inc = base.incidence(terminal, vertices)
ctx = fmpz_mpoly_ctx.get(tuple(f"r{j}" for j in range(11)))


def cofactors():
    """Ground 7 and write both readouts as signed potential minors."""
    variables = ctx.gens()
    lap = [
        [
            sum(inc[e][i] * inc[e][j] * v for e, v in enumerate(variables))
            for j in range(6)
        ]
        for i in range(6)
    ]

    def determinant(vertex=None, readout=None):
        a, b = list(range(6)), list(range(6))
        sign = 1
        if vertex is not None:
            i, j = vertices.index(vertex), vertices.index(readout)
            a.remove(i)
            b.remove(j)
            sign = (-1) ** (i + j)
        value = ctx.constant(0)
        for p in permutations(b):
            value += (
                sign
                * (-1) ** sum(x > y for x, y in combinations(p, 2))
                * prod(lap[i][j] for i, j in zip(a, p))
            )
        out = {}
        for k, c in value.terms():
            power = tuple(
                1 - int(n) - int(terminal[e] == (readout, 7)) for e, n in enumerate(k)
            )
            check(min(power) >= 0 and int(c) == 1, "Multiaffine")
            out[power] = 1
        return ctx.from_dict(out)

    U = determinant()
    check(len(U) == 224 and vertices[-1] == 7, "Trees")
    pieces = {}
    for readout in (5, 6):
        x, y, z = (determinant(i, readout) for i in (3, 4, 6))
        pieces[38 if readout == 5 else 44] = (
            (x - z, y - x, z) if readout == 5 else (z - x, x - y, U - z)
        )
    return U, pieces


def sample(t):
    """Original 16-edge inverse charts. Use degree five on each chain."""
    solve = base.original(190)
    tri, _ = base.rules()
    line = path.rule(1)
    check(
        all(sum(v[0] ** d * w for v, w in line) == Q(1, d + 1) for d in range(6)),
        "Rule",
    )
    r = dict(zip(terminal, map(Q, t), strict=True))
    L = Matrix(inc).transpose() * Matrix(
        [[a / r[e] for a in col] for col, e in zip(inc, terminal)]
    )
    U = L.det() * prod(t)
    z = L.inv()

    def row(j):
        p = [z[vertices.index(j), vertices.index(i)] / r[j, 7] for i in (3, 4, 6)]
        return (p[0] - p[2], p[1] - p[0], p[2])

    a, b = row(5), row(6)
    sums = [Q(0)] * 5
    n = 0
    for g, w in path.rule(0):
        x, y, h = base.inverse_star(r[0, 1] / g, r[0, 5], r[1, 5])
        R = r[0, 1] / (1 - g)
        for ((m, j), s), (u, l), ((q, k), p) in product(
            line, [((1 - f, 1 - o), v) for f, o, v in tri], line
        ):
            i, v = u
            # Shares of 3->9->10->4 are i, v-i, 1-v. Edge 4->10 opposes this order.
            octets = [x, r[0, 3], R * m, y, r[1, 4], R * j, h, r[3, 6]]
            tail = [
                r[3, 4] * i,
                r[4, 7],
                r[3, 4] * (1 - v),
                r[5, 6],
                r[5, 7],
                r[6, 7] * q,
                r[6, 7] * k,
                r[3, 4] * (v - i),
            ]
            D, Y = solve(octets + tail)
            n += 1
            coeff = (
                w * s * l * p / (g * (1 - g) * m * j * q * k * i * (v - i) * (1 - v))
            )
            for direction, tau in ((1, i), (2, v)):
                check(a[0] + a[1] * tau + a[2] * q == Y[12, direction], "57 flow")
                check(
                    q - b[0] - b[1] * tau - b[2] * q == Y[14, direction], "7 to 11 flow"
                )
            for t1, c in enumerate((1, v, q, Y[12, 2], Y[14, 2])):
                sums[t1] += D * coeff * c
    return U, sums, n


def margin(masks, bounds, batch):
    mat = np.array(batch, dtype=np.int32)
    return min(int(mat.min()), 9 - int(mat.max()), int((mat @ masks - bounds).min()))


def scalar_checks(directory):
    U, pieces = cofactors()
    cubes = []
    for t in path.POINTS:
        t = t[:11]
        det, reference, count = sample(t)
        check(
            int(U(*t)) == det and reference[1] * 7 == 6 * reference[0], "Grounded chart"
        )
        cubes.append((t, det, reference, count))
    meta = json.loads((directory / "shares.json").read_bytes())
    checks = []
    for j, row in enumerate(meta):
        data = json.loads((directory / f"share{j}.json").read_bytes())
        check(len(data) == row["terms"] and digest(data) == row["sha256"], "Share hash")
        poly = ctx.from_dict({tuple(p): v for p, v in data})
        check(len(poly) == len(data) and all(p[5] == 7 for p, v in data), "Labels")
        if j == 0:
            terms = sorted([[a[order.index(i)] for i in range(11)], v] for a, v in data)
            check(
                digest(
                    dict(
                        target="V7_2",
                        q=8,
                        core_edges=target,
                        terms=terms,
                        denominator=row["denominator"],
                    )
                )
                == bare["scalar_sha256"],
                "Prior table",
            )
        for t, det, ref, _ in cubes:
            check(
                Q(int(poly(*t)), row["denominator"]) / det**8 == ref[j],
                "Share integral",
            )
        checks.append(poly)
    check(
        7 * meta[0]["denominator"] * checks[1]
        == 6 * meta[1]["denominator"] * checks[0],
        "Paired proportion",
    )
    for slot in pieces:
        for part in pieces[slot]:
            check(part.degrees()[5] <= 1, "Affine")
        check(all(p[5] == 1 for p, v in pieces[slot][1].terms()), "Short")
    target_inc = base.incidence(target, list(range(7)))
    for k in combinations(range(11), 6):
        a = Matrix([inc[i] for i in k]).det()
        b = Matrix([target_inc[order[i]] for i in k]).det()
        check(a * a == b * b, "Terminal correspondence")
    tests = []
    for m in range(3, 7):
        for block in combinations(range(7), m):
            selected = [int(a in block and b in block) for a, b in target]
            if sum(selected) >= m and nx.is_connected(nx.Graph(target).subgraph(block)):
                tests.append((selected, 9 * (sum(selected) + 1 - m)))
    masks = np.array([a for a, n in tests], dtype=np.int32).T
    bounds = np.array([n for a, n in tests], dtype=np.int32)
    slots = []
    for slot, j in ((38, 0), (44, 1), ("38-short", 0)):
        info = json.loads((directory / f"{slot}.meta.json").read_bytes())
        den = info["denominator"]
        result = ctx.constant(0)
        parts = pieces[(38, 44)[j]]
        for row, poly, c in zip(meta, checks, parts, strict=True):
            q, r = divmod(den, row["denominator"])
            check(not r, "Denominator")
            result += q * poly * c
        check([len(c) for c in parts] == info["transfer_terms"], "Transfer support")
        for t, det, ref, _ in cubes:
            check(Q(int(result(*t)), den) / det**9 == ref[3 + j], "Whole inverse chart")
        n = 0
        low = 9
        batch = []
        code = sha256()

        def stream():
            for p, c in result.terms():
                check(p[5] in (7, 8), "Compressed 34 degree")
                if slot != "38-short" or p[5] == 7:
                    yield p, c

        with gzip.open(directory / f"{slot}.scalar.jsonl.gz", "rb") as f:
            for (key, v), line in zip(stream(), f, strict=True):
                p, w = json.loads(line)
                check(
                    sum(p) == 45
                    and int(v) == w
                    and all(int(x) == p[i] for x, i in zip(key, order)),
                    "Marked power",
                )
                code.update(line)
                n += 1
                batch.append(p)
                if len(batch) == 8192:
                    low = min(low, margin(masks, bounds, batch))
                    batch = []
        if batch:
            low = min(low, margin(masks, bounds, batch))
        check(
            n == info["scalar_terms"]
            and low > 0
            and code.hexdigest() == info["scalar_sha256"],
            "Archive",
        )
        slots.append(
            dict(
                slot=slot,
                cofactors=list(map(len, parts)),
                terms=n,
                minimum=low,
                sha256=code.hexdigest(),
            )
        )
    return dict(
        tree_minors=462,
        cut_masks=len(tests),
        slots=slots,
        determinants=sum(r[-1] for r in cubes),
        chart_values=[list(map(str, r[2])) for r in cubes],
    )


def integrate(directory, slot, bank):
    meta = json.loads((directory / f"{slot}.done.json").read_bytes())
    plane = json.loads((directory / f"{slot}.plane.json").read_bytes())
    check(
        meta["slot"] == slot
        and digest(sorted(plane)) == meta["plane_sha256"]
        and len(plane) == meta["plane_rows"]
        and not meta["diagonal_terms"],
        "Plane",
    )

    def terms():
        with gzip.open(directory / f"{slot}.scalar.jsonl.gz", "rb") as f:
            for line in f:
                p, c = json.loads(line)
                yield p + [8], c

    values = []
    for setting in path.SETTINGS:
        rec = dict(terms=terms(), denominator=meta["denominator"])
        values.append(high.angular(9, rec, plane, setting))
    real = path.euler(bank, plane, dict(index=190, channels=meta["channels"]))
    return dict(slot=slot, rows=len(plane), plane_values=values, real_euler=real)


def solve():
    """Current equations in 49 unknowns with four final inhomogeneous rows."""
    eq = set()
    for i in range(3):
        for v in range(12):
            a = [0] * 49
            for e, (u, w) in enumerate(edges):
                a[3 * e + i] = int(u == v) - int(w == v)
            a[48] = int(v == 11) - int(v == 8 + i)
            eq.add(tuple(a))
    graph = nx.Graph(edges)
    count = 0
    for p in nx.algorithms.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        count += 1
        check(
            {p[9], p[10]} == {9, 10}
            and prod(1 if p[u] < p[v] else -1 for u, v in edges)
            == (-1) ** sum(p[u] > p[v] for u, v in combinations(range(8), 2)),
            "Signed orbit",
        )
        for j, (u, v) in enumerate(edges):
            e = edges.index(tuple(sorted((p[u], p[v]))))
            for i in range(3):
                a = [0] * 49
                if p[8 + i] != 11:
                    a[3 * e + p[8 + i] - 8] += 1
                if p[11] != 11:
                    a[3 * e + p[11] - 8] -= 1
                a[3 * j + i] += 1 if p[u] > p[v] else -1
                if any(a):
                    eq.add(tuple(a))
    constraints = Matrix(sorted(eq))
    rank = constraints.rank()
    check((count, len(eq), rank) == (4, 165, 45), "Dimensions")
    rows = constraints.tolist()
    for j in (48, 38, 44, 46):
        row = [int(k == j) for k in range(49)]
        if j == 46:
            row[47] = -1
        rows.append(row)
    M = Matrix(rows)
    rhs = Matrix([[int(i == j + len(eq)) for j in range(4)] for i in range(len(rows))])
    G = M.transpose() * M
    lift = G.inv() * M.transpose() * rhs
    check(M * lift == rhs, "Linear reconstruction")
    return lift, dict(
        rank=rank, equations=len(eq), automorphisms=count, gram=str(G.det())
    )


def break_chain(middle, mass, at):
    """Reattach both 9 and 10 at the surviving side of the open chain."""
    check(at in (0, 1, 2), "Break")
    result = Matrix(middle)
    for j in range(16):
        for k in range(3):
            src = 0 if k == 0 else (1 if k <= at else 2)
            for c in range(mass.ncols()):
                result[3 * j + k, c] = middle[3 * j + src, c]
    for k in range(3):
        # 3 to 9, 9 to 10, 10 to 4. The last physical edge is reversed.
        left = -int(1 <= k <= at)
        for j, n in ((8, left), (15, left + int(k == 1)), (10, -left - int(k > 0))):
            for c in range(mass.ncols()):
                result[3 * j + k, c] = n * mass[0, c]
    return result


def measured():
    """Test electrical responses of the two broken and the contracted networks."""
    I = Matrix(base.incidence(edges, list(range(12))))
    load = Matrix([[int(j == 8 + k) for k in range(3)] for j in range(11)])
    chain = [8, 15, 10]
    checks = []
    for shift in (2, 5, 11, 19):
        resistances = [Q((j + 1) ** 2 + shift, 3 * j + shift) for j in range(16)]

        def current(omit):
            W = Matrix(
                [
                    [Q(x) / resistances[j] if j != omit else 0 for x in row]
                    for j, row in enumerate(I.tolist())
                ]
            )
            T = W * (I.transpose() * W).inv()
            return T, T * load

        def flatten(m):
            return Matrix([[x] for row in m.tolist() for x in row])

        transfer, whole = current(None)
        w = [1 - (transfer * I.transpose())[j, j] for j in chain]
        check(min(w) > 0 and sum(w) < 1, "Unmarked probability")
        actual = [flatten(current(j)[1]) for j in chain]
        recovered = [break_chain(actual[1], Matrix([[1]]), j) for j in range(3)]
        check(actual == recovered, "Omitted flow")
        short = flatten(whole)
        for weight, a in zip(w, actual):
            short -= weight * a
        short /= 1 - sum(w)
        # Test shorted solution by every exterior voltage drop and every charge.
        check(
            I.transpose()
            * Matrix([[short[3 * j + k, 0] for k in range(3)] for j in range(16)])
            == load,
            "Shorted sources",
        )
        drops = Matrix(
            [
                [
                    0 if j in chain else resistances[j] * short[3 * j + k, 0]
                    for k in range(3)
                ]
                for j in range(16)
            ]
        )
        tree = bare["tree"]
        potentials = Matrix([I.tolist()[j] for j in tree]).inv() * Matrix(
            [drops.tolist()[j] for j in tree]
        )
        check(I * potentials == drops, "Shorted cycle voltages")
        checks.append(list(map(str, [1 - sum(w), *w])))
    return checks


def all_moments(left, right, K, raw):
    """Condition on the four outcomes and integrate simultaneous tilts."""
    from math import factorial

    broken = [break_chain(left, K, i) for i in range(3)]
    check(broken[1] == left, "Middle")
    A = 3 * right - broken[0] - broken[2]
    components = [A] + broken
    I = Matrix(base.incidence(edges, list(range(12))))
    for slot, curr in enumerate(components):
        for k in range(3):
            div = I.transpose() * Matrix([curr.tolist()[3 * j + k] for j in range(16)])
            check(
                div
                == Matrix(
                    [[int(v == 8 + k) * x for x in K.tolist()[0]] for v in range(11)]
                ),
                "Vertex balance",
            )
        check(curr.tolist()[48] == K.tolist()[0], "Mass")
        for c in range(K.ncols()):
            check(
                curr[46, c] - curr[47, c] == int(slot != 2) * K[0, c],
                "Dipole conditional",
            )
    a = [1, 1, 5, 1]

    def rise(x, r):
        return factorial(x + r - 1) // factorial(x - 1)

    def moment(b):
        value = Matrix(49, K.ncols())
        for r in range(4):
            value += (a[r] + b[r]) * components[r]
        return Q(prod(rise(p, q) for p, q in zip(a, b)), rise(8, 1 + sum(b))) * value

    def pack_rows(matrix):
        return [list(map(str, row)) for row in matrix.tolist()]

    check(moment([0] * 4) == raw, "Unweighted")
    # Successive fractions have beta parameters (1,7), (1,6), (5,1).
    # Use interior rational nodes and degree-seven interpolation.
    grid = [Q(i, 9) for i in range(1, 9)]
    inv = Matrix([[x**k for x in grid] for k in range(8)]).inv()

    def nodes(f, g):
        from math import comb

        integrals = [
            sum(Q((-1) ** j * comb(g - 1, j), f + k + j) for j in range(g))
            for k in range(8)
        ]
        w = inv * Matrix([[a / integrals[0]] for a in integrals])
        return [(x, w[i, 0]) for i, x in enumerate(grid)]

    grid3 = []
    for (x, u), (y, v), (z, t) in product(nodes(1, 7), nodes(1, 6), nodes(5, 1)):
        w = (x, (1 - x) * y, (1 - x) * (1 - y) * z, (1 - x) * (1 - y) * (1 - z))
        grid3.append((u * v * t, w, [[a**j for j in range(7)] for a in w]))
    rows = []
    for b in product(range(7), repeat=4):
        if sum(b) > 6:
            continue
        sums = [Q(0)] * 4
        for volume, w, powers in grid3:
            v = volume * prod(x[p] for x, p in zip(powers, b))
            for i in range(4):
                sums[i] += v * w[i]
        alt = Matrix(49, K.ncols())
        for i in range(4):
            alt += sums[i] * components[i]
        check(moment(b) == alt, "Simplex integral")
        rows.append([list(b), digest(pack_rows(alt))])
    return dict(
        cells=measured(),
        nodes=len(grid3),
        components=list(map(pack_rows, components)),
        monomials=len(rows),
        moment_sha256=digest(rows),
    )


def tensor(doc):
    lift, info = solve()
    for key in ("rank", "equations", "automorphisms"):
        check(info[key] == doc[key], key)

    def vectors(rows):
        return Matrix([[Q(v.get(k, 0)) for k in path.COLUMNS] for v in rows])

    def records(tab):
        return [
            [
                {k: str(v) for k, v in zip(path.COLUMNS, r) if v}
                for r in tab.tolist()[j : j + 3]
            ]
            for j in range(0, 48, 3)
        ]

    def signs(tab):
        out = []
        for row in tab.tolist()[:48]:
            lo, hi = high.enclosure(row)
            check(lo > 0 or hi < 0 or lo == hi == 0, "Sign enclosure")
            out.append(int(lo > 0) - int(hi < 0))
        return out

    def row(v, i):
        return Matrix([v.tolist()[i]])

    def stack(*args):
        return Matrix([a.tolist()[0] for a in args])

    K = vectors([bare["channels"]])
    check(K == vectors([doc["bare"]]), "Original archive")
    A, B, C = (vectors([r["channels"]]) for r in doc["integrals"])
    raw = lift * stack(K, A, B, Q(3, 8) * K)
    check(
        records(raw) == doc["currents"]
        and signs(raw) == doc["checks"]["signs"]
        and raw.rank() == doc["checks"]["row_rank"],
        "First currents",
    )
    S = (A + row(raw, 37)) / 2
    check((B + row(raw, 43)) / 2 == K / 2, "Averaged 44")

    def endpoint(t):
        # Given 1-rho=y, the mean compressed fraction alpha is (2+y)/3.
        # The short sector C is the constant-limit coefficient multiplied by 1/8.
        alpha = 1 - t / 3
        sym = (1 - alpha) * 8 * C + alpha * Q(8, 7) * (S - C)
        return lift * stack(
            K,
            sym + Q(8, 5) * (1 - t) * (A - S),
            K / 2 + Q(8, 5) * (1 - t) * (B - K / 2),
            t * K,
        )

    left, right = endpoint(Q(0)), endpoint(Q(1))
    check(
        [records(left), records(right)] == doc["density_endpoints"]
        and signs(left) + signs(right) == doc["density_checks"]["signs"],
        "Dipole density",
    )
    check(row(right, 38) / 8 == vectors([doc["slope"]]), "Linear coefficient")
    ranks = Matrix(left.tolist()[:48] + right.tolist()[:48]).rank()
    check(ranks == doc["density_checks"]["row_rank"], "Endpoint rank")
    crossings = []
    for j, (x, y) in enumerate(zip(left.tolist()[:48], right.tolist()[:48])):
        lo, hi = high.enclosure(x)
        a, b = high.enclosure(y)
        if lo * b > 0 or hi * a > 0 or lo * hi * a * b == 0:
            continue
        points = [10**28 * u / (u - v) for u in (lo, hi) for v in (a, b)]
        tilt = [-5 * u / v - 3 for u in (lo, hi) for v in (a, b)]
        c = min(points).floor()
        r = min(tilt).floor()
        check(
            c < min(points) < max(points) < c + 1 and r < min(tilt) < max(tilt) < r + 1,
            "Strict root cells",
        )
        crossings.append([j, str(c), int(r)])
    info["density_crossings"] = crossings
    info["joint"] = all_moments(left, right, K, raw)
    tests = []
    for test in doc["dipole_tests"]:
        m = test["m"]

        # Integrate 105 rho^2(1-rho)^4 times the affine kernel independently.
        def mass(j):
            return Q(105 * 24, prod(m + j + r for r in range(3, 8)))

        integral = mass(0) * left + mass(1) * (right - left)
        check(digest(records(integral)) == test["sha256"], "Moment")
        tests.append(m)
    info.update(
        first_rank=raw.rank(),
        density_rank=ranks,
        moments=tests,
        sign_count=[signs(raw).count(t) for t in (1, -1, 0)],
        basis_sha256=digest([list(map(str, r)) for r in lift.tolist()]),
    )
    return info


def verify(directory):
    result = scalar_checks(directory)
    doc = json.loads((base.BULK / "current_190.json").read_bytes())
    check(
        doc["shares"] == json.loads((directory / "shares.json").read_bytes())
        and doc["route"] == route,
        "Share files",
    )
    slots = (38, 44, "38-short")
    for slot, entry in zip(slots, doc["integrals"], strict=True):
        meta = json.loads((directory / f"{slot}.meta.json").read_bytes())
        check(
            entry == json.loads((directory / f"{slot}.done.json").read_bytes())
            and all(entry[k] == v for k, v in meta.items()),
            "Marked record",
        )
    result["tensor"] = tensor(doc)
    bank = base.calibrate()
    result["integrals"] = [integrate(directory, slot, bank) for slot in slots]
    return result


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), sort_keys=True, indent=1))
