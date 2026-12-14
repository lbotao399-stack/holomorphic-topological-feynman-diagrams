"""Independent determinant and complementary tree replay for the graph 288 current."""

from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import gzip, json, sys
import networkx as nx
import numpy as np
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mpoly_ctx

earlier = import_module("2026-12-13-current190")
base, path, high = earlier.base, earlier.path, earlier.high
check, digest = base.check, base.digest
edges = tuple(map(tuple, base.DATA[288]["edges"]))
bare = json.loads((base.BULK / "bare_288.json").read_bytes())
route = bare["route"]
terminal = tuple(map(tuple, route["edges"]))
order = tuple(route["target_slot"])
target = tuple(path.CORES["V7_2"])
vertices = sorted(set(sum(terminal, ())))
inc = base.incidence(terminal, vertices)
ctx = fmpz_mpoly_ctx.get(tuple(f"r{j}" for j in range(11)))
slots = (15, 16, 17, 18, 19, 20, 33)


def matrices():
    """Coefficient of the rank-one determinant perturbation at a measured edge."""
    g = ctx.gens()
    lap = [
        [sum(inc[k][i] * inc[k][j] * x for k, x in enumerate(g)) for j in range(5)]
        for i in range(5)
    ]

    def det(rows):
        ans = ctx.constant(0)
        for p in permutations(range(5)):
            ans += (-1) ** sum(x > y for x, y in combinations(p, 2)) * prod(
                row[j] for row, j in zip(rows, p)
            )
        out = {}
        for k, c in ans.terms():
            check(min(k) >= 0 and max(k) <= 1, "Power")
            out[tuple(1 - int(x) for x in k)] = int(c)
        return ctx.from_dict(out)

    U = det(lap)
    check(len(U) == 224, "Trees")

    def mark(s):
        j, k = divmod(s, 3)
        index = terminal.index(edges[j])
        load = ([0, 0, 6, -1, 1], [0, 0, 1, -1, 6], [0, 0, 0, 5, 0])[k]
        perturbed = [
            [x + load[r] * inc[index][c] * g[index] for c, x in enumerate(row)]
            for r, row in enumerate(lap)
        ]
        return det(perturbed) - U

    return U, mark


def original(times):
    t = dict(zip(terminal, map(Q, times), strict=True))
    W = Matrix([[v / t[e] for v in row] for e, row in zip(terminal, inc)])
    L = Matrix(inc).transpose() * W
    U = L.det() * prod(t.values())
    T = W * L.inv()

    flows = Matrix([T.tolist()[j] for j in (5, 6, 10)])
    solve = base.original(288)
    tri, _ = base.rules()
    grid = [Q(j, 8) for j in range(1, 8)]
    weights = Matrix([[x**r for x in grid] for r in range(7)]).inv() * Matrix(
        [[Q(1, r + 1)] for r in range(7)]
    )
    values = [Q(0)] * (1 + len(slots))
    dets = 0
    for k, s in enumerate(grid):

        x, y, z = base.inverse_star(t[1, 2], t[1, 3] / s, t[2, 3])
        l, h, k5 = base.inverse_star(t[1, 3] / (1 - s), t[1, 7], t[3, 7])
        a, b = t[3, 6], t[4, 7]
        for (u, v, m), (r, j, n) in product(tri, tri):
            resistance = [
                x,
                y,
                z,
                t[1, 4],
                l,
                t[2, 4],
                t[2, 6],
                h,
                a * (1 - u),
                b * (1 - r),
                k5,
                t[6, 7],
                a * v,
                b * j,
                a * (u - v),
                b * (r - j),
            ]
            D, Y = solve(resistance)
            dets += 1
            jac = (1 - u) * (u - v) * v * (1 - r) * (r - j) * j * s * (1 - s)
            coeff = D * weights[k, 0] * m * n / jac
            compressed = flows * Matrix(
                [[0] * 3, [0] * 3, [u, v, 0], [-j, -j, r - j], [1 - u, 1 - v, 0]]
            )
            check(
                Matrix([Y.tolist()[j] for j in (5, 6, 11)]) == compressed,
                "Direct transfers",
            )
            values[0] += coeff
            for pos, slot in enumerate(slots, 1):
                values[pos] += coeff * Y[slot // 3, slot % 3]
    return U, values, dets


def sources(folder):
    U, mark = matrices()
    share = json.loads((folder / "share0.json").read_bytes())
    meta = json.loads((folder / "shares.json").read_bytes())
    check(len(share) == meta["terms"] and digest(share) == meta["sha256"], "Bare share")
    data = sorted([[8 - a[order.index(i)] for i in range(11)], v] for a, v in share)
    check(
        digest(
            dict(
                target="V7_2",
                q=8,
                core_edges=target,
                terms=data,
                denominator=meta["denominator"],
            )
        )
        == bare["integrations"][0]["scalar_sha256"],
        "Scalar input",
    )

    check(
        all(a[7] == a[9] == 7 and 1 <= a[1] <= 6 and sum(a) == 48 for a, v in share),
        "Compressed powers",
    )
    whole = ctx.from_dict({tuple(a): v for a, v in share})
    charts = []
    for point in path.POINTS:
        t = point[:11]
        det, sums, count = original(t)
        check(
            det == int(U(*t))
            and Q(int(whole(*t)), meta["denominator"]) / det**8 == sums[0],
            "Bare chart",
        )
        charts.append((t, det, sums, count))
    target_inc = base.incidence(target, list(range(7)))
    for k in combinations(range(11), 5):
        a = Matrix([inc[i] for i in k]).det()
        b = Matrix([target_inc[order[i]] for i in range(11) if i not in k]).det()
        check(a * a == b * b, "Dual correspondence")
    tests = []
    for m in range(3, 7):
        for block in combinations(range(7), m):
            selected = [int(a in block and b in block) for a, b in target]
            if sum(selected) >= m and nx.is_connected(nx.Graph(target).subgraph(block)):
                tests.append((selected, 9 * (sum(selected) + 1 - m)))
    masks = np.array([a for a, n in tests], dtype=np.int32).T
    bounds = np.array([n for a, n in tests], dtype=np.int32)
    slots_info = []
    for j, slot in enumerate(slots):

        den = meta["denominator"] * 7
        term = mark(slot)
        top = whole * term
        for t, det, sums, _ in charts:
            check(Q(int(top(*t)), den) / det**9 == sums[j + 1], ("Marked chart", slot))
        code = sha256()
        low = 9
        batch = []
        for key, v in top.terms():
            p = [0] * 11
            for idx, x in zip(order, key):
                p[idx] = 9 - int(x)
            check(sum(p) == 45 and 0 < min(p) <= max(p) < 9, "Homogeneous")
            code.update(
                (json.dumps([p, int(v)], separators=(",", ":")) + "\n").encode("ascii")
            )
            batch.append(p)
            if len(batch) == 8192:
                low = min(low, earlier.margin(masks, bounds, batch))
                batch = []
        if batch:
            low = min(low, earlier.margin(masks, bounds, batch))
        check(low > 0, "Convergence")
        rec = dict(
            slot=slot,
            denominator=den,
            minimum=low,
            transfer_terms=len(term),
            scalar_terms=len(top),
            scalar_sha256=code.hexdigest(),
        )
        print(slot, len(top), rec["scalar_sha256"], file=sys.stderr, flush=True)
        slots_info.append(rec)
    return dict(
        tree_minors=462,
        cut_masks=len(tests),
        slots=slots_info,
        solves=sum(w for t, d, s, w in charts),
        fibres=[list(map(str, s)) for t, d, s, w in charts],
    )


def integrate(folder, row, bank):
    slot = row["slot"]
    meta = json.loads((folder / f"{slot}.done.json").read_bytes())
    plane = json.loads((folder / f"{slot}.plane.json").read_bytes())
    check(all(meta[k] == v for k, v in row.items() if k != "minimum"), "Powers")
    check(
        digest(sorted(plane)) == meta["plane_sha256"]
        and len(plane) == meta["plane_rows"]
        and not meta["diagonal_terms"],
        "Plane",
    )

    def terms():
        sha = sha256()
        with gzip.open(folder / f"{slot}.scalar.jsonl.gz", "rb") as stream:
            for line in stream:
                sha.update(line)
                p, c = json.loads(line)
                yield p + [8], c
        check(sha.hexdigest() == row["scalar_sha256"], "Complete input")

    values = []
    for setting in path.SETTINGS:
        rec = dict(terms=terms(), denominator=meta["denominator"])
        values.append(high.angular(9, rec, plane, setting))
    evidence = path.euler(bank, plane, dict(index=288, channels=meta["channels"]))
    return dict(slot=slot, rows=len(plane), plane_values=values, real_euler=evidence)


def symmetries():
    g = nx.Graph(edges)
    for p in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter():
        check(
            prod(1 if p[u] < p[v] else -1 for u, v in edges)
            == (-1) ** sum(p[u] > p[v] for u, v in combinations(range(8), 2)),
            "Sign",
        )
        yield p


def action(p):
    rows = []
    for u, v in edges:
        j = edges.index(tuple(sorted((p[u], p[v]))))
        sign = 1 if p[u] < p[v] else -1
        for k in range(3):
            a = [0] * 48
            if p[8 + k] != 11:
                a[3 * j + p[8 + k] - 8] += sign
            if p[11] != 11:
                a[3 * j + p[11] - 8] -= sign
            rows.append(a)
    return Matrix(rows)


def constraints():
    rows = set()
    for i in range(3):
        for v in range(12):
            a = [0] * 49
            for e, (u, w) in enumerate(edges):
                a[3 * e + i] = int(u == v) - int(w == v)
            a[48] = int(v == 11) - int(v == 8 + i)
            rows.add(tuple(a))
    for p in symmetries():
        T = action(p)
        for j, line in enumerate(T.tolist()):
            line[j] -= 1
            if p[edges[j // 3][0]] > p[edges[j // 3][1]]:
                line = [-c for c in line]
            if any(line):
                rows.add(tuple(line + [Q(0)]))
    base_rank = Matrix(sorted(rows)).rank()
    nrows = len(rows)

    rows.add(tuple([0] * 47 + [8, -3]))
    labels = [48, *slots]
    n = len(rows)
    M = Matrix(sorted(rows) + [[int(k == j) for k in range(49)] for j in labels])
    R = Matrix(
        [[int(i == n + j) for j in range(len(labels))] for i in range(n + len(labels))]
    )
    print(base_rank, nrows, n, M.rank(), file=sys.stderr)
    gram = M.transpose() * M
    lift = gram.inv() * M.transpose() * R
    check(M * lift == R, "Current solve")
    return lift, dict(
        rank=base_rank,
        equations=nrows,
        gram=str(gram.det()),
        labels=labels,
        columns=[[str(x) for x in r] for r in lift.tolist()],
    )


def split(P):
    """Separate the period rows algebraically modulo the bare mass."""
    forms = []
    for b in ([1, -1, 1], [1, 0, -1], [0, 1, 0]):
        rows = []
        for j in range(16):
            rows.append(
                [sum(P[3 * j + i, k] * v for i, v in enumerate(b)) for k in range(1, 8)]
            )
        forms.append(rows)
    S, X, Y = forms
    anti = [x + y for x, y in zip(X, Y)]
    joint = [s + a for s, a in zip(S, anti)]

    def basis(rows):
        places = []
        for j in range(16):
            if Matrix([rows[k] for k in places + [j]]).rank() > len(places):
                places.append(j)
        return places

    p, q = basis(S), basis(anti)
    check(
        (len(p), len(q), Matrix(joint).rank()) == (2, 3, 5),
        "Symmetric and antisymmetric ranks",
    )
    return (
        p,
        q,
        [
            Matrix([s for j, s in enumerate(table) if j in indices])
            for table, indices in zip(forms, (p, q, q))
        ],
    )


def directions(P, V):
    """Find the common zero sets using exact interpolation of all maximal minors."""
    from flint import fmpq_poly

    p, q, forms = split(P)
    v = V.tolist()
    K = v[0]
    S, X, Y = [T * Matrix(v[1:]) for T in forms]
    fixed = [K] + S.tolist()
    check(Matrix(fixed).rank() == 3, "Symmetric span")

    linked = json.loads((base.BULK / "direct_286.json").read_bytes())
    check(linked["index"] == 286, "Partner")

    def value(r):
        return [Q(r.get(c, 0)) for c in path.COLUMNS]

    def response(weights):
        return Matrix(
            [
                [sum(a * b for a, b in zip(weights, w)) for w in zip(*map(value, v))]
                for v in linked["first_current_coefficients"]
            ]
        )

    L = value(linked["bare_coefficient"])
    fixed_286 = response([1, -1, 1]).tolist()
    both = Matrix(fixed + [L] + fixed_286).rank()
    anti = Matrix([K] + X.tolist() + Y.tolist()).rank()
    check(both == anti == 5, "Joint symmetric and single antisymmetric plane")

    def family(mixed, both=False):
        deg = 2 if mixed else 3
        keep = fixed if mixed else ([K, L] if both else [K])
        size = len(keep) + deg
        A, B = X, Y
        if both:
            A = Matrix(A.tolist() + response([1, 0, -1]).tolist())
            B = Matrix(B.tolist() + response([0, 1, 0]).tolist())
        measures = []
        witness = []
        for sub in combinations(range(A.nrows()), deg):
            for cols in combinations(range(5), size):

                def minor(x, y):
                    rows = (x * A + y * B).tolist()
                    return Matrix(
                        [[r[j] for j in cols] for r in keep + [rows[i] for i in sub]]
                    ).det()

                grid = list(range(-1, deg))
                D = Matrix([[x**j for j in range(deg + 1)] for x in grid])
                c = D.inv() * Matrix([[minor(x, 1)] for x in grid])
                f = fmpq_poly([j[0] for j in c.tolist()])
                check(f[deg] == minor(1, 0) and f(5) == minor(5, 1), "Interpolation")
                row = [f[i] for i in range(deg + 1)]
                if Matrix(measures + [row]).rank() > len(measures):
                    measures.append(row)
                    witness.append(
                        dict(
                            selected=sub, columns=cols, coefficients=list(map(str, row))
                        )
                    )
        gcd = fmpq_poly(measures[0])
        for f in measures[1:]:
            gcd = gcd.gcd(fmpq_poly(f))
        check(len(measures) == deg + 1 and gcd.degree() == 0, "Common zero")
        return dict(degree=deg, gcd=str(gcd), rank=size, forms=witness)

    return dict(
        fixed=p,
        moving=q,
        symmetric=3,
        antisymmetric=family(False),
        mixed=family(True),
        antisymmetric_plane=anti,
        joined_symmetric=both,
        joined_antisymmetric=family(False, True),
    )


def tensor(doc):
    def pack(T):
        rows = [
            {k: str(v) for k, v in zip(path.COLUMNS, line) if v} for line in T.tolist()
        ]
        return [rows[j : j + 3] for j in range(0, 48, 3)]

    def value(row):
        return [Q(row.get(k, 0)) for k in path.COLUMNS]

    def signs(T):
        ans = []
        for row in T.tolist():
            lo, hi = high.enclosure(row)
            check(lo > 0 or hi < 0 or lo == hi == 0, "Sign")
            ans.append(int(lo > 0) - int(hi < 0))
        return ans

    lift, full = constraints()
    check(
        full["rank"] == doc["rank"]
        and full["equations"] == doc["equations"]
        and len(list(symmetries())) == doc["automorphisms"],
        "Original constraints",
    )
    K = value(bare["bare_coefficient"])
    check(K == value(doc["bare"]), "Mass")
    periods = {r["slot"]: value(r["channels"]) for r in doc["integrals"]}
    V = Matrix([K] + [periods[j] for j in slots])
    raw = Matrix((lift * V).tolist()[:48])
    check(
        pack(raw) == doc["currents"]
        and signs(raw) == doc["checks"]["signs"]
        and raw.rank() == doc["checks"]["row_rank"],
        "Original tensor",
    )
    return dict(full=full, signs=signs(raw), directions=directions(lift, V))


def finish(folder, info, checks):
    doc = json.loads((base.BULK / "current_288.json").read_bytes())
    check(
        doc["index"] == 288
        and doc["route"] == route
        and doc["shares"] == json.loads((folder / "shares.json").read_bytes()),
        "Graph",
    )
    for proof, entry, row in zip(checks, doc["integrals"], info["slots"], strict=True):
        slot = row["slot"]
        check(
            proof["slot"] == slot
            and proof["rows"] == entry["plane_rows"]
            and proof["real_euler"]["channels"] == entry["channels"],
            "Euler proofs",
        )
        check(
            entry == json.loads((folder / f"{slot}.done.json").read_bytes()),
            "Result archive",
        )
        meta = json.loads((folder / f"{slot}.meta.json").read_bytes())
        check(all(entry[k] == v for k, v in meta.items()), "Complete metadata")
    info.update(tensor=tensor(doc), integrals=checks)
    return info


def run(folder):
    info = sources(folder)
    bank = base.calibrate()
    return finish(folder, info, [integrate(folder, row, bank) for row in info["slots"]])


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True, indent=1))
