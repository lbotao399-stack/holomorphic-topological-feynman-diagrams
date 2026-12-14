"""Extend the factorial table to all supported disks with a separating cut."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import sys

import atlas

groups = {
    256: [2057],
    512: [2263],
    1024: [505, 873, 1073, 2002, 2150, 2151],
    2048: [486, 549, 568, 661, 1508, 1588, 1691, 1718, 1756, 2116],
    4096: [
        500,
        592,
        663,
        766,
        947,
        957,
        1054,
        1147,
        1232,
        1384,
        1385,
        1466,
        1468,
        1533,
        1751,
        1782,
        2230,
    ],
    8192: [489, 590, 954, 989, 1000, 1001, 1055, 1150, 1230, 1242],
}
orders = {i: t for t, ids in groups.items() for i in ids}


def disks():
    cuts = {
        i
        for group in atlas.records("disk_map")["classes"].values()
        if group["cut"] != "irreducible"
        for i in group["disks"]
    }
    assert len(cuts) == 45 and cuts == set(orders)
    return sorted(orders)


def height():
    h = atlas.height() * 64 * 16**8 // 8**9
    assert h + 32768 < atlas.prod(atlas.primes())
    return h


def load(path, i):
    return atlas.load(path, i, orders[i], cuts=True)


def verify(path, cached=False, scalar=False, only=None):
    path = Path(path).resolve()
    path.mkdir(exist_ok=True, parents=True)
    if not cached:
        exe = atlas.build(path, scalar)
    out = {}
    for i in disks():
        if only is not None and i not in only:
            continue
        atlas.graph(i, cuts=True)
        if not cached:
            atlas.compute(path, i, exe, orders[i], cuts=True)
        out[str(i)] = load(path, i)
        print(i, out[str(i)]["sha256"], file=sys.stderr, flush=True)
    return dict(primes=atlas.primes(), height=height(), disks=out)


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
