"""Every first current with arbitrary powers of the edge dipole on graph 190."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip, json, sys, time, resource
import networkx as nx
from flint import fmpq, fmpz_mpoly_ctx

from direct import CurrentRelations, ROWS, certify, digest, encoded, finish, star
from path_minor import JoinedEngine
from path_bare import SKEL, paired, save
from routes import HERE

t0 = time.monotonic()


def report(*args):
    print(
        round(time.monotonic() - t0, 2),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *args,
        file=sys.stderr,
        flush=True,
    )


(REF,) = (
    row
    for row in json.loads((HERE / "path_bare.json").read_text())["rows"]
    if row["index"] == 190
)
EDGE = tuple(map(tuple, REF["route"]["edges"]))
LABEL = REF["route"]["target_slot"]
ORDER = tuple(LABEL.index(j) for j in range(11))
ROW = ROWS[190]


def reduced(folder):
    assert REF["target"] == "V7_2" and REF["route"]["centers"] == [2]
    obj = JoinedEngine(ROW, tree=tuple(REF["tree"]), max_terms=2000000)
    chains = [tuple(ch.edges) for ch in obj._chains]
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    assert len(obj._bare) == REF["original"]["terms"]
    assert all(set(v) in list(map(set, chains)) for v in ((8, 15, 10), (13, 14)))
    assert [ROW["edges"][j] for j in (8, 15, 10, 13, 14, 12)] == [
        [3, 9],
        [9, 10],
        [4, 10],
        [6, 11],
        [7, 11],
        [5, 7],
    ]
    report("minor", len(obj._bare))
    sums = [{}, {}, {}]
    fact = [factorial(i) for i in range(9)]
    for powers, c in obj._bare.terms():
        p = tuple(map(int, powers))
        alpha = tuple(sum(1 + p[k] for k in chain) for chain in chains)
        assert min(alpha) > 0 and max(alpha) < 8
        assert p[8] == p[10] == 0 and p[15] == 4
        b = c * fmpq(prod(fact[v] for v in p), prod(fact[v - 1] for v in alpha))
        # s10 includes the first two segments, s11 only the first.
        v = fmpq(2 + p[8] + p[15], 3 + p[8] + p[15] + p[10])
        w = fmpq(1 + p[13], 2 + p[13] + p[14])
        for group, a in zip(sums, (b, b * v, b * w)):
            group[alpha] = group.get(alpha, 0) + a
    del obj
    records = []
    for j in range(3):
        group = {k: v for k, v in sums[j].items() if v}
        sums[j].clear()
        steps = []
        n = len(group)
        ed, group = star(edges, group, 2, 8, steps)
        assert tuple(sorted(ed)) == EDGE
        order = [ed.index(e) for e in EDGE]
        den = lcm(*(int(v.q) for v in group.values()))
        terms = sorted([[p[t] for t in order], int(c * den)] for p, c in group.items())
        if j == 0:
            trial = dict(
                target="V7_2",
                q=8,
                core_edges=SKEL["V7_2"],
                denominator=den,
                terms=sorted([[alpha[k] for k in ORDER], c] for alpha, c in terms),
            )
            assert digest(trial) == REF["scalar_sha256"]
        assert all(p[5] == 7 for p, c in terms)
        records.append(
            dict(
                series=n,
                stats=steps,
                denominator=den,
                terms=len(terms),
                sha256=digest(terms),
            )
        )
        save(folder / f"share{j}.json", terms)
        report("terminal", j, n, len(terms))
    save(folder / "shares.json", records)
    assert records[0]["sha256"] == records[1]["sha256"]
    assert 6 * records[1]["denominator"] == 7 * records[0]["denominator"]
    return records


def transfer(ctx):
    # Weighted flow on edges 57 and 67 from sources 3−6, 4−3, 6−7.
    pol = [Counter() for _ in range(6)]
    count = 0
    for edges in combinations(range(11), 6):
        tree = nx.Graph(EDGE[j] for j in edges)
        if len(tree) != 7 or not nx.is_tree(tree):
            continue
        count += 1
        key = tuple(int(j not in edges) for j in range(11))
        for k, (a, b) in enumerate(((3, 6), (4, 3), (6, 7))):
            path = nx.shortest_path(tree, a, b)
            hops = list(zip(path, path[1:]))

            def oriented(u, v):
                return int((u, v) in hops) - int((v, u) in hops)

            pol[k][key] = oriented(5, 7)
            pol[3 + k][key] = int(k == 2) - oriented(6, 7)
    assert count == REF["route"]["trees"] == 224
    return tuple(ctx.from_dict({k: v for k, v in val.items() if v}) for val in pol)


def numerator(folder, meta, slot):
    ctx = fmpz_mpoly_ctx.get(tuple(f"r{i}" for i in range(11)))
    den = lcm(*(s["denominator"] for s in meta))
    terms = transfer(ctx)
    summands = terms[:3] if slot in (38, "38-short") else terms[3:]
    top = ctx.constant(0)
    for k, flow in enumerate(summands):
        items = json.loads((folder / f"share{k}.json").read_bytes())
        assert digest(items) == meta[k]["sha256"]
        poly = ctx.from_dict({tuple(x - 1 for x in alpha): c for alpha, c in items})
        assert len(poly) == len(items)
        top += poly * flow * (den // meta[k]["denominator"])
        del items, poly
        report(slot, "numerator", k, len(top))
    assert top.total_degree() == 34
    # Keep the tree contribution containing edge 34 at level 9.
    if slot == "38-short":
        assert EDGE[5] == (3, 4) and LABEL[5] == 10
        top = 7 * top - ctx.gens()[5] * top.derivative(5)
        assert top.total_degree() == 34
    return top, dict(
        slot=slot,
        denominator=den,
        transfer_terms=list(map(len, summands)),
        scalar_terms=len(top),
    )


def weights(folder, meta, slot):
    poly, rec = numerator(folder, meta, slot)
    code = sha256()

    def iterator():
        with gzip.open(
            folder / f"{slot}.scalar.jsonl.gz", "wb", compresslevel=1
        ) as out:
            for p, c in poly.terms():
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


def solve(folder, rec, data):
    slot = rec["slot"]
    plane = list(paired.rows(*paired.sum_products(9, False, data, rec["denominator"])))
    save(folder / f"{slot}.plane.json", plane)
    report(slot, "plane", len(plane))
    finish(plane, 68, rec)
    assert rec["diagonal_terms"] == 0
    report(slot, rec["channels"])
    save(folder / f"{slot}.done.json", rec)
    return rec


def combine(*terms):
    out = {}
    for c, v in terms:
        for k, q in v.items():
            out[k] = out.get(k, Q(0)) + c * q
    return {k: v for k, v in sorted(out.items()) if v}


def scale(c, v):
    return combine((c, v))


def parameters(entries):
    """K, A, B and the coefficient of m in slot 38 after removing (3)_m/(9)_m."""

    def values(rec):
        return {k: Q(v) for k, v in rec["channels"].items()}

    assert [a["slot"] for a in entries] == [38, 44, "38-short"]
    K = values(REF)
    A, B, C = map(values, entries)
    S = combine((1, A), (-1, B), (Q(21, 32), K))
    L = combine((Q(2, 21), S), (Q(5, 21), C))
    return K, A, B, L


def ratio(n, m):
    return Q(factorial(n + m - 1), factorial(n - 1))


def moment(entries, m):
    """All 16 x 3 original currents times the mth power of the 9→10 dipole."""
    assert type(m) is int and m >= 0
    K, A, B, L = parameters(entries)
    rel = CurrentRelations(ROW)
    h = ratio(3, m) / ratio(9, m)
    bare = scale(ratio(3, m) / ratio(8, m), K)
    free = {
        38: combine((h, A), (m * h, L)),
        44: combine((h, B), (m * h / 16, K)),
        47: scale(-h * (m + 3) / 16, K),
    }
    T = rel.reconstruct(bare, free)
    assert T[15][1] == scale(h * (m + 3) / 16, K)
    return T


def endpoint(entries, t):
    """Linear coefficient of the dipole density after dividing by 105 t²(1−t)⁴."""
    K, A, B, L = parameters(entries)
    h = Q(8, 5) * (1 - t)
    free = {
        38: combine((h, A), (Q(8, 5) * (8 * t - 3), L)),
        44: combine((h, B), ((1 - h) / 2, K)),
        47: scale(-t / 2, K),
    }
    return CurrentRelations(ROW).reconstruct(K, free)


def packed(T):
    return [[encoded(r) for r in row] for row in T]


def flat(T):
    return [r for row in T for r in row]


def tensor(meta, entries):
    rel = CurrentRelations(ROW)
    assert rel.free == [38, 44, 47]
    assert all(
        a["bare_multiplier"] == 1
        and {a["vertex_permutation"][9], a["vertex_permutation"][10]} == {9, 10}
        for a in rel.automorphisms
    )
    K, A, B, L = parameters(entries)
    T = moment(entries, 0)
    assert T[12][1] == combine((1, A), (-2, B), (Q(21, 16), K))
    assert T[14][1] == combine((1, K), (-1, B))
    lo, hi = (endpoint(entries, Q(t)) for t in (0, 1))
    tests = []
    for m in (*range(15), 40, 97):
        h = ratio(3, m) / ratio(9, m)
        P = moment(entries, m)
        for v, u, w in zip(flat(P), flat(lo), flat(hi), strict=True):
            assert v == combine((5 * h / 8, u), ((3 + m) * h / 8, w))
        tests.append(dict(m=m, sha256=digest(packed(P))))
    return dict(
        index=190,
        route=REF["route"],
        bare=encoded(K),
        shares=meta,
        integrals=entries,
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
        currents=packed(T),
        checks=certify(flat(T)),
        slope=encoded(L),
        density_endpoints=[packed(lo), packed(hi)],
        density_checks=certify(flat(lo) + flat(hi)),
        dipole_tests=tests,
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
        for slot in (38, 44, "38-short"):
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
