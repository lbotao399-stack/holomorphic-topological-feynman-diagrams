"""Colour, multiplicities and soft probes of the three-loop determinant."""

import json
import sys
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "code"))
from htk import Graph
from htk.series import series_chains


def sign(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


def waves(case):
    unit = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    if case == 0:
        colors = (0, 1, 2) * 2 + (2,) * 4
        row = [unit[0]] * 3 + [unit[1]] * 3 + unit[2:]
    else:
        assert case in (1, -1)
        colors = (0, 1, 2, 0, 1, 1, 2, 1, 2, 2)
        row = [unit[0]] * 3 + [unit[1]] * 2
        row += [unit[2], tuple(case * x for x in unit[2]), unit[3], unit[4]]
    return colors, row + [tuple(-sum(x) for x in zip(*row, strict=True))]


def groups(case):
    return (3, 3, 4) if not case else (3, 2, 2, 3)


def blocks(seq, sizes):
    out = []
    offset = 0
    for d in sizes:
        out.append(seq[offset : offset + d])
        offset += d
    return out


def splits(seq, sizes):
    if len(sizes) == 1:
        yield seq
        return
    for t in combinations(seq, sizes[0]):
        for tail in splits(tuple(x for x in seq if x not in t), sizes[1:]):
            yield t + tail


@cache
def assignments(case):
    """Exterior sign, powers of the coordinate changes and matrix colours."""
    sizes = groups(case)
    colors = waves(case)[0]
    entries = []
    for ps in product(*(permutations(x) for x in blocks(tuple(range(10)), sizes))):
        # Equal directions stay fixed. Exchanging the last free momenta
        # has determinant -1, as does interchanging e3 and -e3.
        change = sign(ps[-1]) * (sign(ps[2]) if case == -1 else 1)
        entries.append(
            ([colors[i] for p in ps for i in p], change * prod(map(sign, ps)))
        )
    matrix, weights = map(np.array, zip(*entries, strict=True))
    reps = tuple(splits(tuple(range(10)), sizes))
    codes = matrix @ (3 ** np.array(reps).T)
    assert 0 <= codes.min() and codes.max() < 3**10
    return reps, codes.astype(np.uint16), weights, np.array([sign(r) for r in reps])


def tensor(g, outputs):
    """All epsilon colour assignments. Use the same flag order in the Wick sign."""
    eps = np.zeros((3, 3, 3), dtype=np.int64)
    for p in permutations(range(3)):
        eps[p] = sign(p)
    ops = []
    flags = []
    ext = range(g.ne, g.ne + 10)
    for v in range(g.nv):
        row = [e for e, pair in enumerate(g.edges) if v in pair]
        if v in outputs:
            row.append(g.ne + outputs.index(v))
        assert len(row) == 3
        flags.extend((e, v) for e in row)
        ops.extend((eps, row))
    dest = [(e, v) for e, pair in enumerate(g.edges) for v in pair]
    dest += list(zip(ext, outputs, strict=True))
    wick = sign([flags.index(x) for x in dest])
    # A full tensor entry has at most 3^16 terms.
    return wick * np.einsum(*ops, list(ext), optimize="greedy").flatten(order="F")


def induced(g, outputs):
    ng = nx.Graph(g.edges)
    for phi in nx.isomorphism.GraphMatcher(ng, ng).isomorphisms_iter():
        yield tuple(outputs.index(phi[v]) for v in outputs)


def rows():
    data = (HERE.parent / "rooted.jsonl").read_text().splitlines()
    for line in data:
        row = json.loads(line)
        if row["family"] == "bulk3_5":
            yield row["index"], Graph(14, row["edges"])


def chains(g):
    return sorted(series_chains(g), key=lambda x: (x.vertices[0], x.vertices[-1]))


def tetrahedron(g):
    return len({(c.vertices[0], c.vertices[-1]) for c in chains(g)}) == 6


def grouped(g, case):
    """Collect before computing the scalar kernel. Retain one automorphism copy."""
    outputs = tuple(v for v in range(g.nv) if g.degree(v) == 2)
    col = tensor(g, outputs)
    perms = tuple(induced(g, outputs))
    reps, codes, weights, signs = assignments(case)
    summed = signs * (weights @ col[codes])
    nz = np.nonzero(summed)[0]
    sizes = groups(case)
    edge = {}
    cycles = g.cycle_matrix()
    for ch in chains(g):
        for v in ch.vertices[1:-1]:
            edge[outputs.index(v)] = tuple(row[ch.edges[0]] for row in cycles)
    good = set()
    for a, b, c in combinations(range(10), 3):
        x, y, z = edge[a], edge[b], edge[c]
        det = sum(sign(p) * x[p[0]] * y[p[1]] * z[p[2]] for p in permutations(range(3)))
        if det:
            good.add((a, b, c))
    unique = {}
    for i in nz:
        t = reps[i]
        parts = blocks(t, sizes)
        if not all(q in good for q in parts[:-1] if len(q) == 3):
            continue
        if any(
            edge[q[0]] in (edge[q[1]], tuple(-x for x in edge[q[1]]))
            for q in parts[:-1]
            if len(q) == 2
        ):
            continue
        if t not in unique:
            orbit = {
                tuple(j for q in parts for j in sorted(p[x] for x in q)) for p in perms
            }
            if min(orbit) != t:
                continue
            unique[t] = int(summed[i]) * len(orbit)
    if case != -1:
        # Interchanging the two equal-size momentum groups is a reflection.
        # Only combine when the same automatic representative is available.
        for t in list(unique):
            if t not in unique:
                continue
            a, b, c, *d = blocks(t, sizes)
            other = (a + c + b + d[0]) if case else (b + a + c)
            if other in unique:
                unique[t] -= unique.pop(other)
    return outputs, len(perms), {t: c for t, c in unique.items() if c}


if __name__ == "__main__":
    for i, g in rows():
        if tetrahedron(g):
            print(i, *(len(grouped(g, k)[2]) for k in (0, 1, -1)), flush=True)
