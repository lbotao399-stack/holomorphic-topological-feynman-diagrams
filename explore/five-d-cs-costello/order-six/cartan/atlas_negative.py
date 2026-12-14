"""Supplement the 32 possible positive contributions with the 20 signed negatives."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import sys

import atlas

groups = {
    256: [611],
    2048: [1552, 2185],
    4096: [1543, 1601, 1709, 2064, 2065, 2159],
    8192: [542, 551, 575, 1009, 1082, 1151, 1213, 1333, 1548, 1783],
    16384: [1153],
}
orders = {i: t for t, ids in groups.items() for i in ids}


def disks():
    all_disks = {
        i
        for group in atlas.records("disk_map")["classes"].values()
        if group["cut"] == "irreducible"
        for i in group["disks"]
    }
    assert len(all_disks) == 52 and all_disks - set(atlas.disks()) == set(orders)
    return sorted(orders)


def load(path, i):
    return atlas.load(path, i, orders[i])


def verify(path, cached=False, scalar=False, only=None):
    path = Path(path).resolve()
    path.mkdir(exist_ok=True, parents=True)
    if not cached:
        exe = atlas.build(path, scalar)
    out = {}
    for i in disks():
        if only is not None and i not in only:
            continue
        atlas.graph(i)
        if not cached:
            atlas.compute(path, i, exe, orders[i])
        out[str(i)] = load(path, i)
        print(i, out[str(i)]["sha256"], file=sys.stderr, flush=True)
    return dict(primes=atlas.primes(), height=atlas.height(), disks=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", nargs="?")
    parser.add_argument("--cached", action="store_true")
    parser.add_argument("--scalar", action="store_true")
    parser.add_argument("--only", nargs="+", type=int, choices=sorted(orders))
    args = parser.parse_args()
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(args.path or d, args.cached, args.scalar, args.only), indent=2
            )
        )
