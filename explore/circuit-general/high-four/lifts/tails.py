"""Suffix time coordinates for parent numerators."""

from flint import fmpz_mpoly_ctx
import sys
import json
import gzip
from pathlib import Path
from random import Random
from minor import columns, path_of, store_minor
from chart import current_minor, system, point, require, HERE
from frames import first_frame, get_row
from frames import edge_index


def chain_indices(row):
    edges = edge_index(row)
    return [[edges[frozenset(pair)] for pair in zip(chain, chain[1:])] for chain in row["chains"]]


def suffix(row, src=None, *, verbose=True):
    if src is None:
        _, src = first_frame(row)
    graph, flow = system(row, src)
    n = len(flow)
    ctx = fmpz_mpoly_ctx.get(tuple("t" + str(i) for i in range(n)))
    z = ctx.gens()
    point_values = list(range(1, n + 1))
    Random(17).shuffle(point_values)
    v = point_values.copy()
    times = list(z)
    for ids in chain_indices(row):
        for x, y in zip(ids, ids[1:]):
            times[x] -= z[y]
        for x, y in reversed(list(zip(ids, ids[1:]))):
            v[x] += v[y]
    if verbose:
        print("start", row["sk"], row["lengths"], flush=True)
    p = current_minor.numerator(graph, src, flow, determinant=columns, edge_times=times)
    if verbose:
        print("terms", len(p), flush=True)
    require(p(*v) == point((graph, flow), point_values), "Suffix orientation")
    return p


if __name__ == "__main__":
    Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
    for line in gzip.open(HERE / "frames.jsonl.gz"):
        d, index, sk, base, seed, owner, factor, src = json.loads(line)
        if sum(base) != 21 or (len(sys.argv) > 2 and sk != int(sys.argv[2])):
            continue
        dest = path_of(sys.argv[1], sk, base)
        if dest.exists():
            continue
        g = get_row(sk, tuple(base))
        p = suffix(g)
        store_minor(dest, seed, p)
