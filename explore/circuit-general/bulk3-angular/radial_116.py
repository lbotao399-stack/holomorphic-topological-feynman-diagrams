"""Radial two-forest derivative through a chain with zero internal injection."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import prod, factorial
from pathlib import Path
import gc, json
from flint import fmpq as Q
import z5_squares as sq
from z5_blocked import blocked


def radial(folder, index, site, subslots):
    ref, route = sq.select(index)
    data = sq.ROWS[index]
    obj = sq.SparseEngine(data, tree=tuple(ref["tree"]))
    C = obj._chains
    ctx = sq.ChainCurrentPeriods(obj).context
    edges = data["edges"]
    pair = tuple(e for e, E in enumerate(edges) if site in E)
    (target,) = (j for j, r in enumerate(C) if set(pair) == set(r.edges))
    assert len(pair) == 2
    slotpairs = [tuple(map(int, s)) for s in subslots]
    assert all(
        0 <= i <= j < 3 and i != site - 8 and j != site - 8 for i, j in slotpairs
    )
    nonsingle = {e: j for j, r in enumerate(C) for e in r.edges if len(r.edges) > 1}
    single = {r.edges[0]: j for j, r in enumerate(C) if len(r.edges) == 1}
    patterns = defaultdict(list)
    for T, b in sq.forest(data):
        if not any(b[i] * b[j] for i, j in slotpairs):
            continue
        u = tuple(e for e in T if e in nonsingle)
        shift = [0] * len(C)
        for e in T:
            if e in single:
                shift[single[e]] += 1
        patterns[u].append((tuple(shift), b))
    sq.report("patterns", len(patterns), sum(map(len, patterns.values())))
    bare = []
    for v, c in obj._bare.terms():
        p = tuple(int(j) + 1 for j in v)
        a = tuple(sum(p[e] for e in r.edges) for r in C)
        w = Q(c * prod(factorial(z - 1) for z in p), prod(factorial(z - 1) for z in a))
        bare.append((p, a, w))
    lo = min(a[target] for p, a, w in bare)
    hi = max(a[target] for p, a, w in bare)
    assert lo >= 2 and hi <= 7
    slack = sq.slack(obj._core, target, {a for p, a, w in bare})
    sq.report("cuts", slack, lo, hi)
    acc = {s: ctx.constant(0) for s in subslots}
    for u, rows in patterns.items():
        k = Counter(nonsingle[e] for e in u)
        assert k[target] <= 1
        delta = tuple(k[j] - int(j == target) - 1 for j in range(len(C)))
        den = tuple((j, h) for j, l in k.items() for h in range(l))
        vals = defaultdict(Q)
        for p, a, w in bare:
            ptop = prod(p[e] for e in u)
            pbot = prod(a[j] + h for j, h in den)
            diff = 8 * k[target] + 1 - a[target]
            y = tuple(j + t for j, t in zip(a, delta))
            vals[y] += w * Q(ptop * diff, 9 * pbot)
        adjusted = ctx.from_dict(dict(vals))
        for s, (r, t) in zip(subslots, slotpairs):
            V = Counter()
            for n, b in rows:
                V[n] += b[r] * b[t]
            acc[s] += adjusted * ctx.from_dict(dict(V))
    del bare
    sq.record(
        folder / "forest.json",
        dict(
            index=index,
            site=site,
            edges=pair,
            target=target,
            forests=sum(map(len, patterns.values())),
            groups=len(patterns),
            cut=slack,
            minimum=lo,
            maximum=hi,
        ),
    )
    sq.star = blocked
    for slot in subslots:
        t = acc.pop(slot)
        if (folder / f"{slot}.meta.json").exists():
            continue
        gc.collect()
        sq.report(slot, "terms", len(t))
        rec, steps = sq.reduce(obj, route, t, 9)
        sq.report(slot, "scalar", len(rec["terms"]))
        meta = dict(
            slot=slot,
            steps=steps,
            scalar_terms=len(rec["terms"]),
            scalar_sha256=sq.digest(rec),
        )
        sq.record(folder / f"{slot}.scalar.json", rec)
        sq.record(folder / f"{slot}.meta.json", meta)
        del t, rec


def load(folder):
    def get(name):
        return json.loads((folder / name).read_bytes())

    rows = []
    for s in ("00", "02", "22"):
        d = get(f"{s}.done.json")
        q = get(f"{s}.meta.json")
        assert d["slot"] == s and all(d[k] == v for k, v in q.items())
        rec = get(f"{s}.scalar.json")
        assert rec["q"] == 9 and d["scalar_terms"] == len(rec["terms"])
        assert sq.digest(rec) == d["scalar_sha256"]
        plane = get(f"{s}.plane.json")
        assert len(plane) == d["plane_rows"] and not d["diagonal_terms"]
        assert sq.digest(sorted(plane)) == d["plane_sha256"]
        rows.append(d)
    return dict(forest=get("forest.json"), rows=rows)


def orbit(rows):
    from one_square import chart, g, m, Matrix, P
    from itertools import combinations

    data, basis, f, y, proof = chart(116, [])
    x = P([0, 1])
    one = P([1])
    point = (x, one, y)

    def first(label):
        return [
            sum(v * w for v, w in zip(block, point))
            for block in zip(*(g.vector(r) for r in data["currents"][label]))
        ]

    K = [P([z]) for z in g.vector(data["bare"])]
    for labels in combinations(basis, 3):
        T = [K] + [first(i) for i in labels]
        L = [
            ((-1) ** k * m.cofactor([v[:k] + v[k + 1 :] for v in T])) % f
            for k in range(5)
        ]
        if any(L):
            break
    assert any(L)
    assert all(
        sum(a * z for a, z in zip(v, L)) % f == 0
        for v in [K] + [first(i) for i in range(16)]
    )

    def coeff(h):
        z = h % f
        return [z[j] for j in range(f.degree())]

    unknown = [coeff(v * h) for h in point for v in L]
    allrows = [
        coeff(h * t * v) for h, t in combinations_with_replacement(point, 2) for v in L
    ]
    weights = (x * x, 2 * x * y, y * y)
    known = sum(
        h * sum(l * v for l, v in zip(L, g.vector(r["channels"])))
        for h, r in zip(weights, rows, strict=True)
    )
    ranks = [
        Matrix(B).rank()
        for B in ([coeff(v) for v in L], unknown, unknown + [coeff(known)], allrows)
    ]
    assert ranks == [4, 7, 8, 9], ranks
    return dict(
        **proof,
        labels=labels,
        ranks=ranks,
        digest_pairing=m.digest(list(map(str, coeff(known)))),
    )


def receipt(folder):
    data = load(folder)
    return dict(**data, orbit=orbit(data["rows"]))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("--worker", choices=("scalar", "00", "02", "22"))
    a = p.parse_args()
    a.archive.mkdir(exist_ok=True, parents=True)
    if a.worker == "scalar":
        radial(a.archive, 116, 9, ("00", "02", "22"))
    elif a.worker:
        sq.evaluate(a.archive, a.worker)
    else:
        print(json.dumps(receipt(a.archive), indent=1))
