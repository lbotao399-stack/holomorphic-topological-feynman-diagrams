"""Subset determinant for the original linear minor, pivoting on sparse columns."""

import sys
import gzip
import json
from random import Random
from pathlib import Path
from chart import current_minor, system, point, require, HERE
from frames import get_row, first_frame


def columns(matrix, ctx):
    todo = list(zip(*matrix))
    vals = {0: ctx.constant(1)}
    sign = 1
    while todo:

        def cost(row):
            return sum(
                len(v) * len(row[j])
                for s, v in vals.items()
                for j in range(len(row))
                if not s >> j & 1
            )

        i = min(range(len(todo)), key=lambda a: cost(todo[a]))
        row = todo.pop(i)
        if i % 2:
            sign = -sign
        out = {}
        for mask, v in vals.items():
            for j, x in enumerate(row):
                if not x or mask >> j & 1:
                    continue
                p = mask | 1 << j
                if (mask >> (j + 1)).bit_count() % 2:
                    out[p] = out.get(p, 0) - v * x
                else:
                    out[p] = out.get(p, 0) + v * x
        vals = {k: w for k, w in out.items() if w}
        if not vals:
            return ctx.constant(0)
    return sign * next(iter(vals.values()))


def determinant(matrix, ctx):
    if len(ctx.gens()) == 13:
        return current_minor.polynomial_det(matrix, ctx)
    return columns(matrix, ctx)


def path_of(folder, sk, ls):
    return Path(folder) / (str(sk) + "-" + "".join(map(str, ls)) + ".json.gz")


def build(folder, sk, ls):
    dest = path_of(folder, sk, ls)
    if dest.exists():
        return
    row = get_row(sk, ls)
    seed, src = first_frame(row)
    graph, flow = system(row, src)
    print("building", dest, flush=True)
    p = current_minor.numerator(graph, src, flow, determinant=determinant)
    t = list(range(1, len(flow) + 1))
    Random(17).shuffle(t)
    require(p(*t) == point((graph, flow), t) != 0, "Regular minor")
    print("terms", len(p), flush=True)
    store_minor(dest, seed, p)


def store_minor(dest, seed, p):
    tmp = dest.with_suffix(".part")
    with gzip.open(tmp, "wt", compresslevel=2) as out:
        out.write("[" + str(seed) + ",[")
        for j in range(len(p)):
            b = tuple(map(int, p.monomial(j)))
            if j:
                out.write(",")
            out.write("[[" + ",".join(map(str, b)) + "]," + str(p.coefficient(j)) + "]")
        out.write("]]")
    tmp.replace(dest)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    path.mkdir(parents=True, exist_ok=True)
    needed = set()
    for line in gzip.open(HERE / "frames.jsonl.gz"):
        d, index, sk, base, seed, owner, factor, src = json.loads(line)
        if sum(base) < 21 and (len(sys.argv) < 3 or str(sum(base) // 4) == sys.argv[2]):
            needed.add((sk, tuple(base)))
    for sk, ls in sorted(needed):
        if len(sys.argv) > 3 and int(sys.argv[3]) != sk:
            continue
        build(path, sk, ls)
