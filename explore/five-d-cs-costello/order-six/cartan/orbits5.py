"""All rank tests after averaging every five-loop core automorphism."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx, fmpq_mat
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

import fractions5 as positions
import shift
import soft
import star

HERE = Path(__file__).resolve().parent
TESTS = (0, 3, 5, 2, 4, 6)
DIGITS = 60


def columns(term):
    if "weights" in term:
        return term["weights"]
    return [sum(row, []) for row in term["vectors"]]


def restore(path):
    """Generate the same 62 graphs with all test velocities and check the shifted data."""
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((HERE / "star.json").read_bytes())["outputs_sha256"]
    )
    five = [
        r for line in stream.splitlines() if isinstance(r := json.loads(line), dict)
    ]
    selected = {term["j"] for r in five for term in r["terms"]}
    assert len(selected) == 694
    full, cores, _ = soft.collect()
    remaining, _, _ = soft.collect(shift.polynomial_tables())
    cache = defaultdict(list)
    for j, (g, m) in enumerate(sorted(full)):
        if j not in selected:
            continue
        _, edges = soft.census.expanded_graph(cores[g], [1 + i for i in m], 10)
        ((n, mask, _),) = soft.critical(edges)
        V = [i for i in range(13) if mask >> i & 1]
        row = remaining[g, m]
        W = [[row[e, a][d] for e in range(18) for a in range(2)] for d in TESTS]
        D = 16 * row["scale"][0]
        star.insert(cache, j, edges, n, V, D, W)
    records = sorted([r for v in cache.values() for r in v], key=lambda x: x["id"])
    for old, new in zip(five, records, strict=True):
        new["edges"] = list(map(list, new["edges"]))
        assert new["edges"] == old["edges"]
        assert all(new[k] == old[k] for k in ("slots", "id", "cycles"))
        for a, b in zip(old["terms"], new["terms"], strict=True):
            for k in ("j", "flags", "pair"):
                assert a.get(k) == b.get(k)
            assert a["signed_denominator"] == star.SCALE * b["signed_denominator"]
            for v, r in zip(zip(*columns(b)), zip(*columns(a)), strict=True):
                t, u, w, x, y, z = v
                assert tuple(star.combine((t, -t, x, u, y, w, z))) == r
    return records


def symmetry(rep, k):
    G = nx.Graph(rep)
    group = sorted(
        tuple(rep.index(tuple(sorted((w[a], w[b])))) for a, b in rep)
        for w in GraphMatcher(G, G).isomorphisms_iter()
    )
    assert len(group) == len(set(group))
    assert nx.check_planarity(G)[0] == bool(k % 2)
    sub = group
    if k == 1:
        assert nx.is_isomorphic(G, nx.cubical_graph())
        # The subgroup preserving the direction of the first cube edge.
        direction = {0}
        while len(direction) < 4:
            added = direction.copy()
            for e in direction:
                a, b = rep[e]
                for i, (u, v) in enumerate(rep):
                    if {u, v}.isdisjoint((a, b)) and (
                        (G.has_edge(u, a) and G.has_edge(v, b))
                        or (G.has_edge(u, b) and G.has_edge(v, a))
                    ):
                        added.add(i)
            assert added != direction
            direction = added
        sub = [f for f in group if f[0] in direction]
        assert len(direction) == 4 and len(sub) == 16
    return group, [min(f[i] for f in sub) for i in range(12)]


def sample(k, seed, group, levels):
    values = [1 + (71 * seed + 13 * i + 91 * k + 102) ** 5 % 31 for i in levels]
    return sorted({tuple(values[w[i]] for i in range(12)) for w in group})


def run(path):
    ctx.prec = 448
    groups = defaultdict(list)
    reps = []
    for r in restore(path):
        k, h = positions.identify(reps, r)
        groups[k].append((r, h))
    assert len(reps) == 4
    out = []
    for k, rep in enumerate(reps):
        entries = groups[k]
        group, levels = symmetry(rep, k)
        active = [
            any(any(columns(t)[i]) for r, _ in entries for t in r["terms"])
            for i in range(len(TESTS))
        ]
        index = [i for i, a in enumerate(active) if a]
        assert index == (list(range(6)) if k % 2 else [0, 1, 3, 4])
        r = len(index)
        floor = []
        sizes = []
        for seed in range(1, r + 1):
            batch = sample(k, seed, group, levels)
            sizes.append(len(batch))
            row = [arb(0)] * 6
            for T in batch:
                values = positions.evaluate(entries, rep, T)
                # Convert the ordinary section density back to the radial scalar.
                row = [a + b / T[-1] for a, b in zip(row, values, strict=True)]
            floor.append([positions.certified_floor(row[i], DIGITS) for i in index])
        # A^{-1} times the floor error has maximum row sum strictly below one.
        inv = fmpq_mat(floor).inv().tolist()
        bound = r * max(sum(abs(x) for x in row) for row in inv)
        assert bound < 1
        out.append(
            dict(
                core=k,
                automorphisms=len(group),
                edge_classes=len(set(levels)),
                powers=[TESTS[i] for i in index],
                rank=r,
                known=r // 2,
                sizes=sizes,
                floors=floor,
                error_below_power=int(
                    bound.denom().bit_length() - bound.numer().bit_length() - 1
                ),
            )
        )
    return dict(
        digits=DIGITS,
        tests=TESTS,
        records=out,
        rank=sum(x["rank"] for x in out),
        known=sum(x["known"] for x in out),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    print(json.dumps(run(parser.parse_args().path), indent=2))
