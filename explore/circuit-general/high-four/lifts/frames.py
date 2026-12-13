"""A regular chart on each graph, transported from its smallest admissible parent."""

from functools import cache
from random import Random
from math import prod
import gzip
import hashlib
import json
import sys
from chart import HERE, frame, point, system, skeletons, census, record, require
from parents import prev


@cache
def get_row(sk, lengths):
    s = skeletons()[sk]
    runs = iter(lengths)
    grouped = tuple(tuple(next(runs) for _ in range(m)) for m in s[2])
    g = record(sum(lengths) // 4, 0, sk, s, grouped)
    require(g["lengths"] == lengths, "Shape")
    return g


def first_frame(g):
    d, sk = len(g["edges"]) // 4, g["sk"]
    t = list(range(1, 4 * d + 2))
    Random(17).shuffle(t)
    for seed in range(120):
        src = frame(d, sk, seed)
        if point(system(g, src), t):
            return seed, src
    raise ArithmeticError("No regular seed")


def edge_index(g):
    return {frozenset(e): i for i, e in enumerate(g["edges"])}


@cache
def route(sk, lengths):
    parents = prev(sk, lengths) if sum(lengths) > 13 else {}
    if not parents:
        g = get_row(sk, lengths)
        seed, src = first_frame(g)
        identity = list(range(len(g["edges"])))
        return lengths, seed, identity, src

    def key(ls):
        base = route(sk, ls)[0]
        # Choose low dimension first, then concentrate the bivalent vertices.
        return (sum(base), prod(base), base, ls)

    parent = min(parents, key=key)
    J, perm = parents[parent]
    base, seed, owner, old = route(sk, parent)
    source = get_row(sk, parent)
    target = get_row(sk, lengths)
    old_index, new_index = edge_index(source), edge_index(target)
    src = [[0] * (len(old[0]) + 1) for _ in range(len(old) + 4)]
    mapping = [None] * len(target["edges"])
    for i, j in enumerate(perm):
        a = source["chains"][i]
        b = target["chains"][j]
        # Carry an endpoint to the common end of all its incident chains.
        first = set.intersection(
            *(
                set(target["chains"][perm[h]][q] for q in (0, -1))
                for h, c in enumerate(source["chains"])
                if a[0] in (c[0], c[-1])
            )
        )
        if len(first) == 1 and b[-1] in first:
            b = b[::-1]
        if j in J:
            src[b[1]][-1] = (1, 1, 1, -3)[J.index(j)]
            parts = [[b[0], b[1], b[2]]] + [list(z) for z in zip(b[2:], b[3:])]
            old_b = (b[0],) + b[2:]
        else:
            parts = [list(z) for z in zip(b, b[1:])]
            old_b = b
        for x, y in zip(a, old_b, strict=True):
            src[y][:-1] = old[x]
        for x, y, part in zip(a[:-1], a[1:], parts, strict=True):
            value = owner[old_index[frozenset((x, y))]]
            for u, v in zip(part, part[1:]):
                mapping[new_index[frozenset((u, v))]] = value
    require(set(mapping) == set(range(sum(base))) and all(not sum(col) for col in zip(*src)), "Map")
    return base, seed, mapping, src


def produce(d, g):
    sk = g["sk"]
    base, seed, mapping, src = route(sk, g["lengths"])
    sign = 1
    if sum(base) < sum(g["lengths"]):
        rg = get_row(sk, base)
        source = frame(sum(base) // 4, sk, seed)
        target = system(g, src)
        reduced = system(rg, source)
        rng = Random(118)
        for _ in range(20):
            t = [rng.randint(1, 100) for _ in mapping]
            compressed = [0] * sum(base)
            for j, x in zip(mapping, t):
                compressed[j] += x
            p = point(reduced, compressed)
            if p:
                val = point(target, t)
                sign, rem = divmod(val, p)
                require(
                    not rem and abs(sign) == 3 ** (d - sum(base) // 4),
                    ("Scale", d, g["index"], sign, rem),
                )
                break
        else:
            raise ArithmeticError("No sign witness")
    return [d, g["index"], sk, base, seed, mapping, sign, [src[v] for v in g["bivalent"]]]


def main():
    data = bytearray()
    for d in (4, 5):
        for g in census(d):
            line = produce(d, g)
            data.extend((json.dumps(line, separators=(",", ":")) + "\n").encode())
            if g["index"] % 1000 == 0:
                print("frame", d, g["index"], flush=True)
        route.cache_clear()
        get_row.cache_clear()
    print("Frames", hashlib.sha256(data).hexdigest())
    dst = HERE / "frames.jsonl.gz"
    if sys.argv[1:] == ["--write"]:
        dst.write_bytes(gzip.compress(data, mtime=0))
    else:
        require(gzip.decompress(dst.read_bytes()) == data, "Frames changed")


if __name__ == "__main__":
    main()
