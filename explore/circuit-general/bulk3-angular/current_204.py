"""All first currents under both individual dipole tilts on graph 204."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip, json, sys
import networkx as nx
from flint import fmpq_mat, fmpz_mpoly_ctx

from direct import CurrentRelations, ROWS, certify, digest, encoded
from path_bare import SKEL, paired, save
from routes import HERE
from current_190 import combine, scale, ratio, packed, flat, report, solve

(REF,) = (
    row
    for row in json.loads((HERE / "path_bare.json").read_text())["rows"]
    if row["index"] == 204
)
EDGE = tuple(map(tuple, REF["route"]["edges"]))
LABEL = REF["route"]["target_slot"]
ORDER = tuple(LABEL.index(j) for j in range(11))
ROW = ROWS[204]
SLOTS = [33, 34, 35, 46, "22s", "33s", "34s", "43s", "46s"]


def reduced(folder):
    from path_minor import JoinedEngine
    from direct import star
    from math import prod, lcm
    from flint import fmpq

    assert REF["target"] == "V7_2" and REF["route"]["centers"] == [2]
    obj = JoinedEngine(ROW, tree=tuple(REF["tree"]), max_terms=2000000)
    chains = [tuple(ch.edges) for ch in obj._chains]
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    assert len(obj._bare) == REF["original"]["terms"]
    assert all(set(v) in list(map(set, chains)) for v in ((2, 14, 5), (12, 15, 13)))
    fact = [factorial(i) for i in range(9)]
    sums = {}
    for powers, c in obj._bare.terms():
        p = tuple(map(int, powers))
        alpha = tuple(sum(1 + p[k] for k in chain) for chain in chains)
        assert min(alpha) > 0 and max(alpha) < 8
        assert p[2] == p[5] == p[12] == p[13] == 0 and p[14] == p[15] == 4
        b = c * fmpq(prod(fact[v] for v in p), prod(fact[v - 1] for v in alpha))
        assert alpha not in sums
        sums[alpha] = b
    steps = []
    ed, group = star(edges, sums, 2, 8, steps)
    assert tuple(sorted(ed)) == EDGE
    order = [ed.index(e) for e in EDGE]
    den = lcm(*(int(v.q) for v in group.values()))
    terms = sorted([[p[t] for t in order], int(c * den)] for p, c in group.items())
    trial = dict(
        target="V7_2",
        q=8,
        core_edges=SKEL["V7_2"],
        denominator=den,
        terms=sorted([[alpha[k] for k in ORDER], c] for alpha, c in terms),
    )
    assert digest(trial) == REF["scalar_sha256"]
    assert all(p[10] == 7 for p, c in terms)
    meta = dict(
        series=len(sums),
        steps=steps,
        denominator=den,
        terms=len(terms),
        sha256=digest(terms),
    )
    save(folder / "share0.json", terms)
    save(folder / "shares.json", meta)
    report("terminal", meta)
    return meta


def transfer(ctx, slot):
    short = str(slot).endswith("s")
    e, direction = divmod(int(str(slot).rstrip("s")), 3)
    measurements = {7: (3, 4), 11: (5, 7), 14: (0, 1), 15: (6, 7)}
    loads = [(6, 1, -1, -6), (1, 6, -1, -6), (0, 0, 5, -5)][direction]
    # 43s includes the injected unit, so this measures 9 to 1.
    lifts = {7: 0, 11: 0, 14: 6, 15: 1}
    assert e not in (14, 15) or direction == 1
    pol = [Counter(), Counter()]
    count = 0
    for tree in combinations(range(11), 6):
        G = nx.Graph(EDGE[j] for j in tree)
        if len(G) != 7 or not nx.is_tree(G):
            continue
        count += 1
        if short and 10 not in tree:
            continue
        key = tuple(int(j not in tree) for j in range(11))
        a, b = measurements[e]
        pol[0][key] = lifts[e]
        if G.has_edge(a, b):
            G.remove_edge(a, b)
            part = nx.node_connected_component(G, a)
            pol[1][key] = sum(c for v, c in zip((0, 1, 6, 7), loads) if v in part)
    assert count == 224
    return tuple(
        ctx.from_dict({k: v for k, v in series.items() if v}) for series in pol
    )


def weights(folder, meta, slot):
    ctx = fmpz_mpoly_ctx.get(tuple(f"r{i}" for i in range(11)))
    lift, flow = transfer(ctx, slot)
    terms = json.loads((folder / "share0.json").read_bytes())
    assert digest(terms) == meta["sha256"]
    base = ctx.from_dict({tuple(x - 1 for x in p): c for p, c in terms})
    if slot == "43s":
        factor = 420
        split = ctx.from_dict(
            {tuple(x - 1 for x in p): c * (factor // (8 - p[0])) for p, c in terms}
        )
        top = base * lift * factor + split * flow
    else:
        factor = 1
        top = base * (lift + flow)
    assert top.total_degree() == 34
    rec = dict(
        slot=slot,
        denominator=meta["denominator"] * 7 * factor,
        transfer_terms=[len(lift), len(flow)],
        scalar_terms=len(top),
    )
    code = sha256()

    def iterator():
        with gzip.open(
            folder / f"{slot}.scalar.jsonl.gz", "wb", compresslevel=1
        ) as out:
            for p, c in top.terms():
                alpha = [int(p[i]) + 1 for i in ORDER]
                line = (
                    json.dumps([alpha, int(c)], separators=(",", ":")) + "\n"
                ).encode("ascii")
                code.update(line)
                out.write(line)
                yield alpha, c

    reflected, data = paired.aggregate(
        dict(core_edges=SKEL["V7_2"], q=9, terms=iterator())
    )
    assert not reflected
    rec.update(scalar_sha256=code.hexdigest(), groups=len(data))
    save(
        folder / f"{slot}.weights.json", [[a, b, d, c] for (a, b, d), c in data.items()]
    )
    save(folder / f"{slot}.meta.json", rec)
    report(slot, "groups", len(data))
    return rec, data


def reverse(row):
    """Rows of the symmetry and conservation system fixed by chain reversal."""
    out = [[0] * 49 for _ in range(36)]
    for j, (a, b) in enumerate(row["edges"]):
        for d in range(3):
            out[3 * a + d][3 * j + d] = 1
            out[3 * b + d][3 * j + d] = -1
    for d in range(3):
        out[3 * (8 + d) + d][48] = -1
        out[33 + d][48] = 1
    p = [1, 0, 2, 4, 3, 5, 7, 6, 9, 8, 11, 10]
    matrix = [[0, 1, 0], [1, 0, 0], [-1, -1, -1]]
    for j, (a, b) in enumerate(row["edges"]):
        u, v = p[a], p[b]
        k = row["edges"].index(sorted([u, v]))
        for d in range(3):
            z = [0] * 49
            z[3 * j + d] = 1
            for h, x in enumerate(matrix):
                z[3 * k + h] -= (1 if u < v else -1) * x[d]
            out.append(z)
    assert fmpq_mat(out).rank() == 39
    return out


def check_rows(rows, values):
    assert all(
        not combine(*[(c, v) for c, v in zip(r, values, strict=True) if c])
        for r in rows
    )


def short(values, K):
    equations = reverse(ROW)
    selected = [22, 33, 34, 43, 46]
    for j in (23, 35, 44, 47):
        equations.append([int(k == j) - int(j == 47 and k == 48) for k in range(49)])
    system, rank = fmpq_mat(equations).rref()
    assert rank == 43
    output = [None] * 48 + [K]
    for j in selected:
        output[j] = scale(8, values[f"{j}s"])
    output[43] = combine((1, output[43]), (-1, K))
    for i in range(rank):
        z = [Q(int(x.p), int(x.q)) for x in system.tolist()[i]]
        pivot = next(j for j, v in enumerate(z) if v)
        assert output[pivot] is None
        output[pivot] = combine(*[(-z[k], output[k]) for k in selected + [48]])
    check_rows(equations, output)
    assert all(not output[3 * e + 2] for e in range(16) if e != 15)
    return [output[j : j + 3] for j in range(0, 48, 3)]


def conditional(entries):
    """Short circuit, left omitted, middle omitted, right omitted on 6,10,11,7."""
    values = {r["slot"]: {k: Q(v) for k, v in r["channels"].items()} for r in entries}
    K = {k: Q(v) for k, v in REF["channels"].items()}
    rel = CurrentRelations(ROW)
    assert rel.free == [33, 34, 35, 46, 47]
    F = rel.reconstruct(
        K, {**{j: values[j] for j in rel.free[:-1]}, 47: scale(Q(3, 8), K)}
    )
    A = short(values, K)
    L, M, R = ([None] * 16 for _ in range(3))
    for e in range(16):
        if e in (12, 13, 15):
            continue
        z = scale(Q(8, 5), F[e][2])
        x, y = [
            combine((Q(8, 7), F[e][j]), (Q(-1, 7), A[e][j]), (Q(1, 7), z))
            for j in (0, 1)
        ]
        L[e] = [x, y, {}]
        M[e] = [x, y, z]
        R[e] = [combine((1, x), (-1, z)), combine((1, y), (-1, z)), {}]
    L[15] = [{}, {}, K]
    M[15] = [{}, {}, {}]
    R[15] = [K, K, K]
    eq = reverse(ROW)
    for T in (L, M, R):
        T[12] = [combine((1, T[15][j]), (-int(j == 2), K)) for j in range(3)]
        T[13] = [combine((-1, v), (1, K)) for v in T[15]]
        check_rows(eq[:36], flat(T) + [K])
    check_rows(eq, flat(M) + [K])
    check_rows(
        eq, [combine((1, x), (1, y)) for x, y in zip(flat(L), flat(R))] + [scale(2, K)]
    )
    endpoints = (A, L, M, R)
    assert moment(endpoints, 0) == F
    return K, F, endpoints


def exchange(T):
    """Transport a current array by the involution swapping the complete chains."""
    p = [6, 7, 5, 3, 4, 2, 0, 1, 10, 11, 8, 9]
    s = [[0, 0, 1], [-1, -1, -1], [1, 0, 0]]
    P = [None] * 16
    for j, (a, b) in enumerate(ROW["edges"]):
        u, v = p[a], p[b]
        k = ROW["edges"].index(sorted([u, v]))
        P[k] = [
            combine(*[((1 if u < v else -1) * s[h][d], w) for h, w in enumerate(T[j])])
            for d in range(3)
        ]
    return P


def moment(endpoints, m, exponents=(0, 0, 0, 0), left=False):
    """Either chain. Powers are in order all present, first, middle and last omitted."""
    assert (
        type(m) is int and m >= 0 and all(type(x) is int and x >= 0 for x in exponents)
    )
    assert len(exponents) == 4
    a = [x + y for x, y in zip((1, 1, 5, 1), exponents)]
    r = sum(a)
    c = ratio(r - a[2], m) / ratio(r, m) / ratio(8, sum(exponents))
    for j, x in zip((1, 1, 5, 1), exponents):
        c *= ratio(j, x)
    weights = [
        c * Q(x, r + m) * (1 if j == 2 else Q(r - a[2] + m, r - a[2]))
        for j, x in enumerate(a)
    ]
    out = [
        [combine(*[(u, T[e][d]) for u, T in zip(weights, endpoints)]) for d in range(3)]
        for e in range(16)
    ]
    return exchange(out) if left else out


def direct(T, left):
    return combine((1, T[14][0]), (-1, T[14][1])) if left else T[15][2]


def crossings(F, ends, left):
    """Sign changes for all nonnegative powers of one direct reading."""
    A, L, M, R = map(flat, map(exchange, ends) if left else ends)
    cond = [
        combine((Q(1, 3), a), (Q(1, 3), l), (Q(1, 3), r)) for a, l, r in zip(A, L, R)
    ]
    rows = flat(F)
    signs = certify(rows + cond)["signs"]
    initial, terminal = signs[:48], signs[48:]
    gained = [i for i, (f, p) in enumerate(zip(initial, terminal)) if not f and p]
    assert gained == [22] and terminal[22] == (1 if left else -1)
    flips = [i for i, (f, p) in enumerate(zip(initial, terminal)) if f * p < 0]
    thresholds = {1: 3, 9: 37} if left else {30: 37, 31: 3}
    assert sorted(thresholds) == flips
    for i, m in thresholds.items():
        near = [combine((8, rows[i]), (s, cond[i])) for s in [m - 1, m]]
        assert certify(near)["signs"] == [-1, 1]
        for k, scalar in zip([m - 1, m], near):
            assert flat(moment(ends, k, left=left))[i] == scale(
                ratio(3, k) / ratio(8, k) / (8 + k), scalar
            )
    return dict(gained=gained, first_positive=thresholds, limit_signs=terminal)


def tensor(meta, entries):
    K, F, ends = conditional(entries)
    assert exchange(F) == F
    checks = []
    for m in (*range(12), 37, 96):
        for x in ((0, 0, 0, 0), (1, 2, 3, 4), (5, 1, 7, 2)):
            T = moment(ends, m, x)
            U = moment(ends, m, x, left=True)
            assert exchange(U) == T
            bare = combine((1, T[13][2]), (1, T[15][2]))
            check_rows(reverse(ROW)[:36], flat(T) + [bare])
            check_rows(reverse(ROW)[:36], flat(U) + [bare])
            a = sum(x) + 8
            extra = scale(Q(a - 5 - x[2] + m, a + m), bare)
            assert direct(T, False) == direct(U, True) == extra
            checks.append(
                dict(m=m, powers=list(x), sha256=digest([packed(T), packed(U)]))
            )
    ab = direct(moment(ends, 1), True)
    assert direct(moment(ends, 1, left=True), False) == ab
    lr = combine((Q(9, 8), K), (-8, ab))
    for m in range(1, 13):
        cross = direct(moment(ends, m), True)
        assert cross == combine(
            (Q(3, 8) * ratio(3, m) / ratio(8, m), K),
            (-Q(m, 8) * ratio(4, m - 1) / ratio(10, m - 1), lr),
        )
    rel = CurrentRelations(ROW)
    return dict(
        index=204,
        route=REF["route"],
        bare=encoded(K),
        shares=meta,
        integrals=entries,
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
        currents=packed(F),
        checks=certify(flat(F)),
        conditional=[packed(T) for T in ends],
        conditional_checks=certify(sum((flat(T) for T in ends), [])),
        joint=dict(ab=encoded(ab), lr=encoded(lr), checks=certify([ab, lr])),
        moment_checks=checks,
        crossings=dict(left=crossings(F, ends, True), right=crossings(F, ends, False)),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--export", type=Path)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--stop", choices=["shares", "weights"])
    opt = p.parse_args()
    with TemporaryDirectory() as tmp:
        folder = opt.export or Path(tmp)
        folder.mkdir(exist_ok=True, parents=True)
        meta = (
            json.loads((folder / "shares.json").read_bytes())
            if opt.resume
            else reduced(folder)
        )
        if opt.stop == "shares":
            sys.exit(0)
        entries = []
        for slot in SLOTS:
            done = folder / f"{slot}.done.json"
            if opt.resume and done.exists():
                entries.append(json.loads(done.read_bytes()))
                continue
            if opt.resume and (folder / f"{slot}.meta.json").exists():
                rec = json.loads((folder / f"{slot}.meta.json").read_bytes())
                data = {
                    (tuple(a), tuple(b), d): c
                    for a, b, d, c in json.loads(
                        (folder / f"{slot}.weights.json").read_bytes()
                    )
                }
            else:
                rec, data = weights(folder, meta, slot)
            if opt.stop != "weights":
                entries.append(solve(folder, rec, data))
            del rec, data
        if opt.stop != "weights":
            print(json.dumps(tensor(meta, entries), indent=1))
