"""Collect the full current minor by the twelve core resistance powers."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, gcd, lcm
from pathlib import Path
from types import SimpleNamespace
import json
import sys
import time

import networkx as nx
from flint import fmpz_mpoly_ctx
from direct import ROWS
from path_minor import JoinedEngine
from bulk3_periods import Graph, tree_flow, current_minor


def incidence(row):
    edges = [tuple(sorted(e)) for e in row["edges"]]
    g = nx.Graph(edges)
    sides = []
    for i in range(8, 12):
        u, v = sorted(g[i])
        assert v < 8
        sides.append((edges.index((u, i)), edges.index((v, i))))
    other = [i for i in range(16) if i not in sum(sides, ())]
    assert len(set(other)) == 8
    ctx = fmpz_mpoly_ctx.get(tuple(f"r{i}" for i in range(16)))
    R = ctx.gens()
    weights = [None] * 16
    for i, (u, v) in enumerate(sides):
        weights[u] = R[8 + i] * R[12 + i]
        weights[v] = R[8 + i]
    for i, e in enumerate(other):
        weights[e] = R[i]
    return weights


def collect(i, tree):
    row = ROWS[i]
    G = Graph(12, row["edges"])
    assert nx.is_tree(nx.Graph(row["edges"][j] for j in tree))
    C = G.cycle_matrix(tree)
    src = (
        [[0] * 3 for _ in range(8)]
        + [[int(k == j) for j in range(3)] for k in range(3)]
        + [[-1] * 3]
    )
    f = [[int(x) for x in e] for e in tree_flow(G, src, tree)]
    eng = JoinedEngine.__new__(JoinedEngine)
    eng.max_terms = 32000000
    eng.budget = 7500000
    if i == 175:
        eng.suffix = 10
    proxy = SimpleNamespace(n=5, N=16, C=C)
    return current_minor.numerator(
        proxy, src, f, edge_times=incidence(row), determinant=eng._determinant
    )


def grouped(poly):
    powers = None
    vals = []
    for i in range(len(poly)):
        exps = poly.monomial(i)
        c = poly.coefficient(i)
        if exps[:12] != powers:
            if vals:
                assert powers > exps[:12]
                yield tiny(degrees, vals)
            powers = exps[:12]
            degrees = tuple(map(int, exps[8:12]))
            assert max(degrees) <= 4
            vals = []
        vals.append((tuple(map(int, exps[12:])), int(c)))
    if vals:
        yield tiny(degrees, vals)


def tiny(degrees, vals):
    """Normalize the sign and content of one entire length coefficient."""
    g = gcd(*(v for e, v in vals))
    if vals[0][1] < 0:
        g = -g
    return degrees, tuple((e, v // g) for e, v in vals)


@lru_cache(None)
def offsets(degrees):
    return [
        (
            sum(5**i * j for i, j in enumerate(p)),
            comb(d[0], p[0]) * comb(d[1], p[1]) * comb(d[2], p[2]) * comb(d[3], p[3]),
        )
        for d in [tuple(4 - v for v in degrees)]
        for p in product(*(range(k + 1) for k in d))
    ]


def row(degrees, vals):
    u = defaultdict(int)
    for (a, b, c, d), val in vals:
        j = a + 5 * b + 25 * c + 125 * d
        for s, v in offsets(degrees):
            u[j + s] += v * val
    return {i: v for i, v in u.items() if v}


def sparse_basis(rows, D):
    for x in rows:
        while x:
            p = max(x)
            if p not in D:
                a = gcd(*x.values())
                if x[p] < 0:
                    a = -a
                D[p] = x if a == 1 else {k: v // a for k, v in x.items()}
                break
            y = D[p]
            a, b = x[p], y[p]
            g = gcd(a, b)
            a, b = a // g, b // g
            if b != 1:
                x = {k: v * b for k, v in x.items()}
            for j, w in y.items():
                v = x.get(j, 0) - w * a
                if v:
                    x[j] = v
                else:
                    x.pop(j, None)


def residue(D):
    from flint import fmpq

    # The surviving coordinates are free. Express pivots in terms of
    # them, with one common denominator, then pack into disjoint bits.
    E = {}
    den = 1
    ids = 0
    for i in range(625):
        if i not in D:
            E[i] = {ids: fmpq(1)}
            ids += 1
        else:
            x = D[i]
            vals = defaultdict(fmpq)
            for j, r in x.items():
                if j == i:
                    continue
                for k, v in E[j].items():
                    vals[k] -= r * v
            E[i] = {k: v / x[i] for k, v in vals.items() if v}
            den = lcm(den, *(int(v.q) for v in E[i].values()))
    v = [[(k, int(den * c)) for k, c in m.items()] for m in E.values()]
    high = max([1] + [abs(c) for a in v for k, c in a])
    mod = high.bit_length() + 43
    # Every row uses the 4-binomial lift in each share (mass <=2^16),
    # and l1 coefficient mass below 2^27 checked below.
    code = [sum(c << (mod * k) for k, c in a) for a in v]

    @lru_cache(None)
    def vector(degrees, powers):
        a, b, c, d = powers
        j = a + 5 * b + 25 * c + 125 * d
        return sum(val * code[j + s] for s, val in offsets(degrees))

    def test(key):
        degrees, terms = key
        return sum(c * vector(degrees, p) for p, c in terms)

    return test


def runner(i, tree, expect):
    # The finite-field witness selects a target size. Independence is
    # proved again over Q. A second pass checks every single length row.
    a = time.monotonic()
    P = collect(i, tree)
    assert P
    print(i, "expanded", len(P), time.monotonic() - a, file=sys.stderr, flush=True)
    D = {}
    test = lambda x: True
    marked = set()
    used = 0
    cap = 700
    for k, key in enumerate(grouped(P)):
        if key in marked:
            continue
        if not test(key):
            continue
        marked.add(key)
        if len(marked) >= cap:
            used += len(marked)
            for x in sorted(marked, key=lambda w: (len(w[1]) * len(offsets(w[0])), w)):
                sparse_basis([row(*x)], D)
                if len(D) == expect:
                    break
            marked.clear()
            print(
                "basis",
                k,
                used,
                len(D),
                time.monotonic() - a,
                file=sys.stderr,
                flush=True,
            )
            if len(D) == expect:
                break
            test = residue(D)
            cap = min(700, (expect - len(D)) * 2)
    if len(D) < expect:
        sparse_basis((row(*x) for x in marked), D)
    print("found", len(D), time.monotonic() - a, file=sys.stderr, flush=True)
    assert len(D) == expect
    test = residue(D)
    mass = 0
    for k, key in enumerate(grouped(P)):
        mass = max(mass, sum(abs(c) for a, c in key[1]))
        assert not test(key)
    assert mass < 2**27
    return dict(
        index=i,
        tree=list(tree),
        rank=len(D),
        terms=len(P),
        groups=k + 1,
        maximum_mass=mass,
    )


def inputs():
    here = Path(__file__).resolve().parent
    rev = here.parents[2] / "notes/reviews"

    def read(name):
        return json.loads((rev / ("2026-12-13-" + name + ".json")).read_text())

    # These three classes and the cut class have independent proofs.
    lower = read("share-ranks")["modular"]["computed"]
    uppers = read("share-faces")["upper"]
    special = {289, 334}
    for name in ("current-triangles", "current-stars"):
        special.update(r["index"] for r in read(name)["cases"])
    required = [i for i in range(69, 410) if i not in special and lower[i] < uppers[i]]
    assert len(required) == 91
    catalog = {
        r["index"]: r
        for file in ("path_bare.json", "more_bare.json")
        for r in json.loads((here / file).read_text())["rows"]
    }
    trees = json.loads((here / "share_trees.json").read_text())
    return {
        i: (
            tuple(catalog[i]["tree"] if i in catalog else trees.get(str(i), [])),
            lower[i],
            (
                None
                if i in (175, 210)
                else catalog.get(i, {}).get("original", {}).get("terms")
            ),
        )
        for i in required
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("indices", nargs="*", type=int)
    opt = parser.parse_args()
    if opt.cache:
        opt.cache.mkdir(parents=True, exist_ok=True)
    records = inputs()
    out = []
    for i in opt.indices or sorted(records):
        tree, rank, previous = records[i]
        assert len(tree) == 11
        file = opt.cache / ("%d.json" % i) if opt.cache else None
        if file and file.exists():
            result = json.loads(file.read_text())
        else:
            result = runner(i, tree, rank)
            if file:
                tmp = file.with_suffix(".tmp")
                tmp.write_text(json.dumps(result))
                tmp.replace(file)
        assert (result["index"], result["rank"], result["tree"]) == (
            i,
            rank,
            list(tree),
        )
        if previous is not None:
            assert result["terms"] == previous
        out.append(result)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
