"""An exterior current square at level nine and the deleted-chain term."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import numpy as np
from z5_squares import (
    ChainCurrentPeriods,
    SparseEngine,
    ROWS,
    digest,
    select,
    record,
    evaluate,
    reduce,
    star,
)
from transport import WheelReduction


def cuts(edges, terms):
    def nullity(selected):
        root = list(range(8))
        h = 0
        for j in selected:
            a, b = edges[j]
            x, y = root[a], root[b]
            if x == y:
                h += 1
            else:
                root = [x if t == y else t for t in root]
        return h

    all_edges = range(len(edges))
    powers = np.array(terms, dtype=np.int16)
    assert len(powers) and powers.shape[1] == len(edges)
    assert np.all(powers.sum(axis=1) == 9 * nullity(all_edges))
    assert np.all(powers > 0)
    checks = []
    for n in range(1, len(edges)):
        for S in combinations(all_edges, n):
            h = nullity(S)
            if h == 0 or any(nullity(set(S) - {j}) == h for j in S):
                continue
            margin = int(powers[:, S].sum(axis=1).min()) - 9 * h
            assert margin > 0, (S, margin)
            checks.append([S, margin])
    return dict(
        subsets=len(checks), minimum=min(r[1] for r in checks), digest=digest(checks)
    )


def generate(folder):
    ref, route = select(112)
    obj = SparseEngine(ROWS[112], tree=tuple(ref["tree"]))
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    target = next(j for j, v in enumerate(obj._chains) if 15 in v.edges)
    link = next(j for j, v in enumerate(obj._chains) if 8 in v.edges)
    T = obj._chains[target].edges
    assert set(T) == {13, 14, 15}
    assert all((v[13], v[14], v[15]) == (0, 0, 4) for v, c in obj._bare.terms())
    assert all(v[target] == 6 for v, c in chain.base.terms())
    R = chain.context.gens()[target]
    U = chain.U
    B = U.derivative(target)
    A = U - R * B
    q = B.derivative(link)
    p = A.derivative(link)
    W = sum(
        obj.C[k][8] * obj.C[l][15] * chain.adjugate[k][l]
        for k in range(5)
        for l in range(5)
    )
    assert not W.derivative(target) and W**2 == p * B - A * q
    bare = chain.base // (R**6)
    assert bare * R**6 == chain.base
    E = tuple(e for k, e in enumerate(obj._core) if k != target)
    values = {}
    for powers, c in (bare * q).terms():
        t = tuple(int(y) + 1 for k, y in enumerate(powers) if k != target)
        assert not powers[target]
        values[bytes(t)] = c
    boundary_test = cuts(E, [list(t) for t in values])
    log = []
    E, values = star(E, values, 0, 9, log)
    wheel = WheelReduction(E)
    assert wheel.core == "W4"
    result = wheel.integrate(
        ((list(t), Fraction(int(c.p), int(c.q))) for t, c in values.items()), 9
    )
    exterior = dict(edges=E, terms=sorted((list(t), str(c)) for t, c in values.items()))
    record(folder / "boundary.json", exterior)
    boundary = dict(
        steps=log,
        cut=boundary_test,
        moves=wheel.moves,
        sha256=digest(exterior),
        channels={("z" + str(k) if k else "1"): str(c) for k, c in result.items()},
    )
    record(folder / "boundary.meta.json", boundary)
    del values, exterior
    poly = chain.base * R * p
    terms = [[int(a) + 1 for a in t] for t, c in poly.terms()]
    interior_test = cuts(obj._core, terms)
    del terms
    rec, steps = reduce(obj, route, poly, 9)
    record(folder / "xx.scalar.json", rec)
    record(folder / "xx.meta.json", dict(steps=steps, scalar_sha256=digest(rec)))
    record(folder / "xx.cuts.json", interior_test)


def collect(folder):
    def read(s):
        return json.loads((folder / s).read_bytes())

    b = read("boundary.meta.json")
    d = read("xx.done.json")
    meta = read("xx.meta.json")
    assert all(d[k] == v for k, v in meta.items())
    assert b["sha256"] == digest(read("boundary.json"))
    assert d["scalar_sha256"] == digest(read("xx.scalar.json"))
    plane = read("xx.plane.json")
    assert (
        len(plane) == d["plane_rows"]
        and d["plane_sha256"] == digest(sorted(plane))
        and not d["diagonal_terms"]
    )
    a = {k: Fraction(v) for k, v in d["channels"].items()}
    c = {k: Fraction(v) for k, v in b["channels"].items()}
    assert set(a) == set(c) == {"1", "z3", "z5"}
    ans = {k: str((8 * a[k] - c[k]) * Fraction(5, 84)) for k in sorted(a)}
    return dict(
        index=112,
        edge=8,
        source=[10, 11],
        boundary=b,
        interior=d,
        cut=read("xx.cuts.json"),
        square=ans,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    folder = args.folder
    folder.mkdir(parents=True, exist_ok=True)
    if not args.resume or not (folder / "xx.cuts.json").is_file():
        generate(folder)
    if not args.resume or not (folder / "xx.done.json").is_file():
        evaluate(folder, "xx")
    print(json.dumps(collect(folder), indent=1))
