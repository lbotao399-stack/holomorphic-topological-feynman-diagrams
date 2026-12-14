"""All first currents and the period rank for every rational direction on graph 288."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip, json, sys
import networkx as nx
from flint import fmpq, fmpq_mat, fmpz_mpoly_ctx

from direct import SparseEngine, star, CurrentRelations, ROWS, certify, digest, encoded
from path_bare import SKEL, paired, save
from routes import HERE
from current_190 import scale, packed, flat, report, solve

REF = json.loads((HERE / "bare_288.json").read_text())
EDGE = tuple(map(tuple, REF["route"]["edges"]))
LABEL = REF["route"]["target_slot"]
ORDER = tuple(LABEL.index(j) for j in range(11))
ROW = ROWS[288]
SLOTS = [15, 16, 17, 18, 19, 20, 33]


def reduced(folder):
    assert ROW == REF["original"] and REF["route"]["centers"] == [0, 5]
    obj = SparseEngine(ROW, tree=tuple(REF["cycle_tree"]))
    chains = [tuple(ch.edges) for ch in obj._chains]
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    assert len(obj._bare) == REF["original_numerator"]["terms"]
    assert all(set(v) in list(map(set, chains)) for v in ((8, 14, 12), (9, 15, 13)))
    fact = [factorial(i) for i in range(9)]
    sums = {}
    for powers, c in obj._bare.terms():
        p = tuple(map(int, powers))
        alpha = tuple(sum(1 + p[k] for k in chain) for chain in chains)
        assert min(alpha) > 0 and max(alpha) < 8
        assert p[8] == p[9] == p[12] == p[13] == 0 and p[14] == p[15] == 4
        b = c * fmpq(prod(fact[v] for v in p), prod(fact[v - 1] for v in alpha))
        assert alpha not in sums
        sums[alpha] = b
    steps = []
    ed, group = star(edges, sums, 0, 8, steps)
    ed, group = star(ed, group, 5, 8, steps)
    assert tuple(sorted(ed)) == EDGE
    order = [ed.index(e) for e in EDGE]
    den = lcm(*(int(v.q) for v in group.values()))
    terms = sorted([[p[t] for t in order], int(c * den)] for p, c in group.items())
    trial = dict(
        target="V7_2",
        q=8,
        core_edges=SKEL["V7_2"],
        denominator=den,
        terms=sorted([[8 - alpha[k] for k in ORDER], c] for alpha, c in terms),
    )
    assert digest(trial) == REF["integrations"][0]["scalar_sha256"]
    assert all(p[7] == p[9] == 7 for p, c in terms)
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
    e, direction = divmod(slot, 3)
    a, b = ROW["edges"][e]
    assert e in (5, 6, 11) and (a, b) in EDGE
    loads = [(6, 1, -1, -6), (1, 6, -1, -6), (0, 0, 5, -5)][direction]
    pol = {}
    count = 0
    for tree in combinations(range(11), 5):
        G = nx.Graph(EDGE[j] for j in tree)
        if len(G) != 6 or not nx.is_tree(G):
            continue
        count += 1
        key = tuple(int(j not in tree) for j in range(11))
        if G.has_edge(a, b):
            G.remove_edge(a, b)
            part = nx.node_connected_component(G, a)
            pol[key] = sum(c for v, c in zip((3, 6, 4, 7), loads) if v in part)
    assert count == 224
    return ctx.from_dict({k: v for k, v in pol.items() if v})


def weights(folder, meta, slot):
    ctx = fmpz_mpoly_ctx.get(tuple(f"r{i}" for i in range(11)))
    flow = transfer(ctx, slot)
    terms = json.loads((folder / "share0.json").read_bytes())
    assert digest(terms) == meta["sha256"]
    base = ctx.from_dict({tuple(x - 1 for x in p): c for p, c in terms})
    top = base * flow
    assert top.total_degree() == 43
    rec = dict(
        slot=slot,
        denominator=meta["denominator"] * 7,
        transfer_terms=len(flow),
        scalar_terms=len(top),
    )
    code = sha256()

    def iterator():
        with gzip.open(
            folder / f"{slot}.scalar.jsonl.gz", "wb", compresslevel=1
        ) as out:
            for p, c in top.terms():
                alpha = [8 - int(p[i]) for i in ORDER]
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


def tensor(meta, entries):
    rel = CurrentRelations(ROW)
    K = {k: Q(s) for k, s in REF["bare_coefficient"].items()}
    assert rel.rank == 40 and [r["slot"] for r in entries] == SLOTS
    measurements = {
        e["slot"]: {k: Q(v) for k, v in e["channels"].items()} for e in entries
    }
    measurements[47] = scale(Q(3, 8), K)
    measurements[48] = K
    eq = list(rel.rows) + [[int(i == j) for i in range(49)] for j in measurements]
    inv, r = fmpq_mat(eq).transpose().rref()
    assert r == 49
    channels = sorted(set().union(*(set(v) for v in measurements.values())))
    rhs = [[0] * len(channels) for _ in rel.rows] + [
        [fmpq(v.get(k, Q(0)).numerator, v.get(k, Q(0)).denominator) for k in channels]
        for v in measurements.values()
    ]
    rm, r = fmpq_mat([list(a) + b for a, b in zip(eq, rhs)]).rref()
    assert r == 49
    out = [
        {k: Q(str(rm[i, 49 + t])) for t, k in enumerate(channels) if rm[i, 49 + t]}
        for i in range(49)
    ]
    F = rel.reconstruct(K, {i: out[i] for i in rel.free})
    assert flat(F) + [K] == out
    return dict(
        index=288,
        route=REF["route"],
        bare=encoded(K),
        shares=meta,
        integrals=entries,
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
        currents=packed(F),
        checks=certify(flat(F)),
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
