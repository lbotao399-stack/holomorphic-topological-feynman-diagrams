"""One direct response square, compressing prior to the forest convolution."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from math import prod, factorial
from pathlib import Path
from flint import fmpq as Q
import z5_squares as sq
from z5_blocked import blocked
from z5_112 import jobs
import gc, json, ctypes

indices = (151, 146, 130, 135, 148, 109, 154)


def trim():
    gc.collect()
    f = getattr(ctypes.CDLL(None), "malloc_trim", None)
    if f is not None:
        f(0)


def direct(index, folder):
    ref, route = sq.select(index)
    data = sq.ROWS[index]
    obj = sq.SparseEngine(data, tree=tuple(ref["tree"]))
    C = obj._chains
    ctx = sq.ChainCurrentPeriods(obj).context
    slot = jobs(index)[0]
    k = int(slot[0])
    assert slot == str(k) * 2
    assert data["edges"][15] in ([8, 9], [9, 10], [10, 11])
    mapping = {e: j for j, r in enumerate(C) for e in r.edges}
    target = mapping[15]
    chains = [j for j, r in enumerate(C) if len(r.edges) > 1]
    assert target in chains
    multi = tuple(e for j in chains for e in C[j].edges)
    assert len(multi) == 7
    fibers = defaultdict(Counter)
    for T, b in sq.forest(data):
        if not b[k]:
            continue
        assert b[k] ** 2 == 1
        u = tuple(e for e in T if e in multi)
        z = Counter(mapping[e] for e in T)
        fibers[u][tuple(z[j] for j in range(len(C)))] += 1
    forests = sum(sum(G.values()) for G in fibers.values())
    groups = {u: ctx.from_dict(dict(G)) for u, G in fibers.items()}
    raw = defaultdict(lambda: defaultdict(int))
    powers = set()
    for v, c in obj._bare.terms():
        p = tuple(int(z) + 1 for z in v)
        alpha = tuple(sum(p[e] for e in r.edges) for r in C)
        assert p[15] == 5 and alpha[target] == 7
        powers.add(alpha)
        y = tuple(t - 1 - int(j == target) for j, t in enumerate(alpha))
        raw[tuple(p[e] for e in multi)][y] += c
    cuts = sq.slack(obj._core, target, powers)
    proof = dict(
        index=index,
        slot=slot,
        forests=forests,
        groups=len(groups),
        blocks=len(raw),
        cut=cuts,
    )
    sq.report("compressed", proof)
    total = ctx.constant(0)
    while raw:
        tag, table = raw.popitem()
        P = dict(zip(multi, tag))
        summand = ctx.constant(0)
        for u, F in groups.items():
            h = {e: P[e] + int(e in u) - int(e == 15) for e in multi}
            beta = Q(
                prod(factorial(x - 1) for x in h.values()),
                prod(factorial(sum(h[e] for e in C[j].edges) - 1) for j in chains),
            )
            summand += F * beta * Q(4 if 15 in u else -4, 9)
        total += ctx.from_dict(dict(table)) * summand
    del raw, fibers, groups, powers
    trim()
    sq.report("numerator", len(total))
    sq.star = blocked
    rec, steps = sq.reduce(obj, route, total, 9)
    trim()
    sq.report("scalar", len(rec["terms"]))
    meta = dict(
        slot=slot,
        steps=steps,
        scalar_terms=len(rec["terms"]),
        scalar_sha256=sq.digest(rec),
    )
    sq.record(folder / f"{slot}.scalar.json", rec)
    sq.record(folder / "forest.json", proof)
    sq.record(folder / f"{slot}.meta.json", meta)


def receipt(index, folder):
    from z5_end_square import rank
    from z5_end import collect

    slot = jobs(index)[0]

    def load(name):
        return json.loads((folder / name).read_bytes())

    assert json.loads(
        json.dumps(collect(index, folder.parent / f"htf{index}"))
    ) == json.loads(
        (Path(__file__).resolve().parent / f"current_{index}.json").read_bytes()
    )
    record = load(f"{slot}.scalar.json")
    meta = load(f"{slot}.meta.json")
    done = load(f"{slot}.done.json")
    assert record["q"] == 9 and len(record["terms"]) == meta["scalar_terms"]
    assert sq.digest(record) == meta["scalar_sha256"]
    del record
    assert done["diagonal_terms"] == 0 and all(done[k] == v for k, v in meta.items())
    plane = load(f"{slot}.plane.json")
    assert (
        len(plane) == done["plane_rows"]
        and sq.digest(sorted(plane)) == done["plane_sha256"]
    )
    proof = load("forest.json")
    assert (
        proof["index"] == index
        and proof["slot"] == slot
        and proof["cut"]["minimum"] >= 2
    )
    return dict(forest=proof, integral=done, rank=rank(index, done["channels"], []))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("i", type=int, choices=indices)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--worker", choices=("scalar", "angular"))
    a = p.parse_args()
    folder = a.archive / f"htfsq{a.i}"
    folder.mkdir(exist_ok=True, parents=True)
    if a.worker == "scalar":
        direct(a.i, folder)
    elif a.worker == "angular":
        collect_groups = sq.multiply.aggregate

        def consume(record):
            groups = collect_groups(record)
            del record["terms"]
            trim()
            return groups

        sq.multiply.aggregate = consume
        sq.evaluate(folder, jobs(a.i)[0])
    else:
        print(json.dumps(receipt(a.i, folder), indent=1))
