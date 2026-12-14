"""A determinant replay of both 204 transfers, including the shorted chain."""

from functools import cache
from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import prod, lcm
from pathlib import Path
import gzip, json, sys
import networkx as nx
import numpy as np
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mpoly_ctx

earlier = import_module("2026-12-13-current190")
base, path, high = earlier.base, earlier.path, earlier.high
check, digest = base.check, base.digest
edges = tuple(map(tuple, base.DATA[204]["edges"]))
bare = next(
    x
    for x in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
    if x["index"] == 204
)
route = bare["route"]
terminal = tuple(map(tuple, route["edges"]))
order = tuple(route["target_slot"])
target = tuple(path.CORES["V7_2"])
vertices = sorted(set(sum(terminal, ())))
inc = base.incidence(terminal, vertices)
ctx = fmpz_mpoly_ctx.get(tuple(f"r{j}" for j in range(11)))
slots = (33, 34, 35, 46, "22s", "33s", "34s", "43s", "46s")


def matrices():
    """Coefficient of the rank-one determinant perturbation at a measured edge."""
    g = ctx.gens()
    lap = [
        [sum(inc[k][i] * inc[k][j] * x for k, x in enumerate(g)) for j in range(6)]
        for i in range(6)
    ]

    def det(rows):
        ans = ctx.constant(0)
        for p in permutations(range(6)):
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

    @cache
    def mark(s):
        j, k = divmod(s, 3)
        edge = (0, 1) if j == 14 else (6, 7) if j == 15 else edges[j]
        index = terminal.index(edge)
        load = ([6, 1, 0, 0, 0, -1], [1, 6, 0, 0, 0, -1], [0, 0, 0, 0, 0, 5])[k]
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
    prob = T[10, 5]
    flows = Matrix([T.tolist()[v] for v in (0, 5, 9, 10)])
    solve = base.original(204)
    tri, _ = base.rules()
    grid = [Q(j, 8) for j in range(1, 8)]
    weights = Matrix([[x**r for x in grid] for r in range(7)]).inv() * Matrix(
        [[Q(1, r + 1)] for r in range(7)]
    )
    values = [Q(0)] * (2 + len(slots))
    dets = 0
    for k, s in enumerate(grid):
        x, y, z = base.inverse_star(t[0, 1] / (1 - s), t[0, 5], t[1, 5])
        a, b = t[0, 1] / s, t[6, 7]
        for (u, v, m), (r, j, n) in product(tri, tri):
            resistance = [
                x,
                t[0, 3],
                a * (1 - u),
                y,
                t[1, 4],
                a * v,
                z,
                t[3, 4],
                t[3, 6],
                t[4, 7],
                t[5, 6],
                t[5, 7],
                b * (1 - r),
                b * j,
                a * (u - v),
                b * (r - j),
            ]
            D, Y = solve(resistance)
            dets += 1
            jac = (1 - u) * (u - v) * v * (1 - r) * (r - j) * j * s * (1 - s)
            coeff = D * weights[k, 0] * m * n / jac
            compressed = flows * Matrix(
                [
                    [u, v, 0],
                    [1 - u, 1 - v, 0],
                    [0] * 3,
                    [0] * 3,
                    [0] * 3,
                    [-j, -j, r - j],
                ]
            )
            for col in range(3):
                check(
                    Y[7, col] == compressed[1, col]
                    and Y[11, col] == compressed[2, col],
                    "Direct edges",
                )
                check(
                    Y[14, col] + int(col == 1) == -Y[5, col]
                    and Y[14, col] == s * compressed[0, col] + [1 - u, -v, 0][col],
                    "Parallel lift",
                )
                check(
                    Y[15, col] == compressed[3, col] + [j, j, 1 - r + j][col],
                    "Unmerged lift",
                )
            values[0] += coeff
            values[1] += coeff * s
            for pos, slot in enumerate(slots, 2):
                if isinstance(slot, int):
                    edge, direction = divmod(slot, 3)
                    value = Y[edge, direction]
                else:
                    edge, direction = divmod(int(slot[:-1]), 3)
                    index = {7: 1, 11: 2, 14: 0, 15: 3}[edge]
                    link = [s, 1, 1, 1][index]
                    # Place an extra wire at 67 by cancelling its voltage.
                    corrected = (
                        prob * compressed[index, direction]
                        + (int(index == 3) - flows[index, 5]) * compressed[3, direction]
                    )
                    offset = Y[edge, direction] - link * compressed[index, direction]
                    value = link * corrected + prob * (offset + int(edge == 14))
                values[pos] += coeff * value
    return U, values, dets


def sources(folder):
    U, mark = matrices()
    share = json.loads((folder / "share0.json").read_bytes())
    meta = json.loads((folder / "shares.json").read_bytes())
    check(len(share) == meta["terms"] and digest(share) == meta["sha256"], "Bare share")
    data = sorted([[a[order.index(i)] for i in range(11)], v] for a, v in share)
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
        == bare["scalar_sha256"],
        "Scalar input",
    )
    check(all(a[10] == 7 and 1 <= a[0] <= 6 for a, v in share), "Compressed powers")
    whole = ctx.from_dict({tuple(a): v for a, v in share})
    multiple = lcm(*(8 - a[0] for a, v in share))

    def moments(j):
        return 1 if not j else multiple // (8 - j)

    split = ctx.from_dict({tuple(a): v * moments(a[0]) for a, v in share})
    charts = []
    for point in path.POINTS:
        t = point[:11]
        det, sums, count = original(t)
        check(
            det == int(U(*t))
            and Q(int(whole(*t)), meta["denominator"]) / det**8 == sums[0],
            "Bare fibre",
        )
        check(
            Q(int(split(*t)), multiple * meta["denominator"]) / det**8 == sums[1],
            "Split fibre",
        )
        charts.append((t, det, sums, count))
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
    slots_info = []
    for j, slot in enumerate(slots):
        raw = int(str(slot).rstrip("s"))
        correction = {43: 6, 46: 1}.get(raw, 0)
        factor = 420 if raw == 43 else 1
        den = meta["denominator"] * 7 * factor
        adjustment = whole * U * correction * factor
        term = mark(raw)
        if raw == 43:
            check(factor % multiple == 0, "Split")
            top = adjustment + split * term * (factor // multiple)
        else:
            top = adjustment + whole * term
        if str(slot).endswith("s"):
            top = ctx.from_dict({p: int(v) for p, v in top.terms() if p[10] == 7})
        for t, det, sums, _ in charts:
            check(Q(int(top(*t)), den) / det**9 == sums[j + 2], ("Marked chart", slot))
        code = sha256()
        low = 9
        batch = []
        for key, v in top.terms():
            p = [0] * 11
            for idx, x in zip(order, key):
                p[idx] = int(x)
            check(sum(p) == 45 and p[7] in (7, 8), "Homogeneous")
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


def constraints(short):
    rows = set()
    for i in range(3):
        for v in range(12):
            a = [0] * 49
            for e, (u, w) in enumerate(edges):
                a[3 * e + i] = int(u == v) - int(w == v)
            a[48] = int(v == 11) - int(v == 8 + i)
            rows.add(tuple(a))
    for p in symmetries():
        if short and {p[10], p[11]} != {10, 11}:
            continue
        T = action(p)
        for j, line in enumerate(T.tolist()):
            line[j] -= 1
            if p[edges[j // 3][0]] > p[edges[j // 3][1]]:
                line = [-c for c in line]
            if any(line):
                rows.add(tuple(line + [Q(0)]))
    base_rank = Matrix(sorted(rows)).rank()
    nrows = len(rows)
    if short:
        for j in range(16):
            row = [0] * 49
            row[3 * j + 2] = 1
            row[48] = -int(j == 15)
            rows.add(tuple(row))
    else:
        for slot in (42, 47):
            row = [0] * 49
            row[slot] = 8
            if slot == 42:
                row[43] = -8
            row[48] = -3
            rows.add(tuple(row))
    labels = [48, 22, 33, 34, 43, 46] if short else [48, 33, 34, 35, 46]
    n = len(rows)
    M = Matrix(sorted(rows) + [[int(k == j) for k in range(49)] for j in labels])
    R = Matrix(
        [[int(i == n + j) for j in range(len(labels))] for i in range(n + len(labels))]
    )
    print(short, base_rank, nrows, n, M.rank(), file=sys.stderr)
    gram = M.transpose() * M
    lift = gram.inv() * M.transpose() * R
    check(M * lift == R, "Raw and short solve")
    return lift, dict(
        rank=base_rank,
        equations=nrows,
        gram=str(gram.det()),
        labels=labels,
        columns=[[str(x) for x in r] for r in lift.tolist()],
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
    evidence = path.euler(bank, plane, dict(index=204, channels=meta["channels"]))
    return dict(slot=slot, rows=len(plane), plane_values=values, real_euler=evidence)


def omissions(raw, short, K):
    """Solve all three broken networks with a single exact linear system."""
    equations = []
    rhs = []

    def insert(pairs=(), constant=None):
        line = [0] * 144
        for j, c in pairs:
            line[j] += c
        equations.append(line)
        rhs.append(constant if constant is not None else [Q(0)] * len(K))

    for j, edge in enumerate([12, 15, 13]):
        for a in range(3):
            insert([(48 * j + 3 * edge + a, 1)])
            for v in range(12):
                insert(
                    [
                        (48 * j + 3 * i + a, int(v == u) - int(v == w))
                        for i, (u, w) in enumerate(edges)
                    ],
                    [(int(v == 8 + a) - int(v == 11)) * x for x in K],
                )
    for edge in range(16):
        if edge not in (12, 13, 15):
            x = 3 * edge
            insert([(x + 2, 1)])
            insert([(96 + x + 2, 1)])
            for c in (x, x + 1):
                insert([(c, 1), (48 + c, -1)])
                insert([(96 + c, 1), (48 + c, -1), (48 + x + 2, 1)])
    rows = (8 * raw - short).tolist()
    for j in range(48):
        insert([(j, 1), (j + 48, 5), (j + 96, 1)], rows[j])
    M, R = Matrix(equations), Matrix(rhs)
    G = M.transpose() * M
    X = G.inv() * M.transpose() * R
    check(M * X == R, "All omission equations")
    return [short] + [Matrix(X.tolist()[j : j + 48]) for j in range(0, 144, 48)], dict(
        rank=M.rank(), equations=len(equations), gram=str(G.det())
    )


def mixed(components, exponents, m):
    """Expand the dipole before integrating ordinary simplex powers."""
    from math import comb, factorial

    matrix = Matrix(48, len(path.COLUMNS))
    for j, term in enumerate(components):
        weight = Q(0)
        for k in range(m + 1):
            powers = [
                u + b + int(a == j) + k * int(a == 2)
                for a, (u, b) in enumerate(zip([0, 0, 4, 0], exponents))
            ]
            weight += Q(
                (-1) ** k * comb(m, k) * 210 * prod(factorial(i) for i in powers),
                factorial(sum(powers) + 3),
            )
        matrix += weight * term
    return matrix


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

    raw_lift, full = constraints(False)
    short_lift, reduced = constraints(True)
    check(
        full["rank"] == doc["rank"] and full["equations"] == doc["equations"],
        "Symmetries",
    )
    periods = {r["slot"]: value(r["channels"]) for r in doc["integrals"]}
    K = value(bare["channels"])
    check(K == value(doc["bare"]), "Mass")
    raw = raw_lift * Matrix([K] + [periods[j] for j in full["labels"][1:]])
    short = short_lift * Matrix(
        [K]
        + [
            [8 * v - int(j == 43) * k for k, v in zip(K, periods[f"{j}s"])]
            for j in reduced["labels"][1:]
        ]
    )
    raw, short = Matrix(raw.tolist()[:48]), Matrix(short.tolist()[:48])
    check(
        pack(raw) == doc["currents"]
        and signs(raw) == doc["checks"]["signs"]
        and raw.rank() == doc["checks"]["row_rank"],
        "Original tensor",
    )
    cases, broken = omissions(raw, short, K)
    check([pack(T) for T in cases] == doc["conditional"], "Conditional tensors")
    stack = Matrix([line for T in cases for line in T.tolist()])
    check(
        stack.rank() == doc["conditional_checks"]["row_rank"]
        and signs(stack) == doc["conditional_checks"]["signs"],
        "Conditional ranks",
    )
    (exchange,) = [action(p) for p in symmetries() if p[10] == 8]
    check(exchange * raw == raw, "Chain exchange")
    history = []
    for item in doc["moment_checks"]:
        T = mixed(cases, item["powers"], item["m"])
        check(digest([pack(T), pack(exchange * T)]) == item["sha256"], "Moment")
        history.append([item["m"], item["powers"]])
    check(len(history) == 42, "Tests")
    # Evaluate each integer before and through the last crossing by
    # alternating integration. Compare the leading affine coefficients
    # to control the rest of the half-line.
    slope = cases[0] + cases[1] + cases[3]
    traces = {"left": [], "right": []}
    mass = Q(1)
    for degree in range(41):
        T = mixed(cases, [0] * 4, degree)
        check(3 * (degree + 8) * T == mass * (24 * raw + degree * slope), "Affine tilt")
        traces["right"].append(signs(T))
        traces["left"].append(signs(exchange * T))
        mass *= Q(3 + degree, 8 + degree)
    crossings = {}
    for side, rows in traces.items():
        limit = signs(slope if side == "right" else exchange * slope)
        check(rows[-1] == [t or u for t, u in zip(limit, rows[0])], "Later signs")
        flips = {}
        gained = []
        for slot in range(48):
            for m in range(1, len(rows)):
                if rows[m][slot] != rows[m - 1][slot]:
                    if not rows[m - 1][slot]:
                        check(m == 1, "Initial zero")
                        gained.append(slot)
                    else:
                        check(rows[m - 1][slot] == -1 and rows[m][slot] == 1, "Rising")
                        flips[str(slot)] = m
        proof = dict(gained=gained, first_positive=flips, limit_signs=limit)
        check(proof == doc["crossings"][side], "Sign record")
        crossings[side] = dict(trace=digest(rows), **proof)
    joint = mixed(cases, [0] * 4, 1)
    cross = [joint[42, j] - joint[43, j] for j in range(joint.ncols())]
    q = [Q(9, 8) * k - 8 * a for k, a in zip(K, cross)]
    check(
        cross == value(doc["joint"]["ab"]) and q == value(doc["joint"]["lr"]), "Joint"
    )
    return dict(
        full=full,
        short=reduced,
        omission=broken,
        conditional_rank=stack.rank(),
        signs=signs(stack),
        joint_signs=signs(Matrix([cross, q])),
        tilts=history,
        crossings=crossings,
    )


def finish(folder, info, checks):
    doc = json.loads((base.BULK / "current_204.json").read_bytes())
    check(
        doc["index"] == 204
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
    # The middle 10→11 readout under 9→11 receives one unit
    # on the right break and zero on each of the other two breaks.
    c = {x["slot"]: x["channels"] for x in doc["integrals"]}
    for col in path.COLUMNS:
        check(
            8 * (Q(c[46].get(col, 0)) - Q(c["46s"].get(col, 0)))
            == Q(bare["channels"].get(col, 0)),
            "Break sum",
        )
    info.update(tensor=tensor(doc), integrals=checks)
    return info


def run(folder):
    info = sources(folder)
    bank = base.calibrate()
    return finish(folder, info, [integrate(folder, row, bank) for row in info["slots"]])


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True, indent=1))
