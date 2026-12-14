"""Signed directional bounds on each of the five distinguished edge orbits."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import sys

import rank_prices as pr

orbits = (9, 0, 2, 4, 3)
probes = pr.directions + [
    (1, j, j * j)
    for j in (
        1,
        4,
        9,
        16,
        25,
        36,
        49,
        64,
        81,
        100,
        144,
        196,
        256,
        400,
        625,
        900,
        1024,
        2500,
        10000,
    )
]


def certify(records):
    parts = {}
    for d, rec in records.items():
        pr.verify(rec, False, d, probes)
        U = pr.totals([rec])
        parts[d] = {"stream": rec, "bounds12": [pr.compact(v, 10**12) for v in U]}
    out = pr.certified(list(records.values()), probes)
    out["streams"] = parts
    out["bounds12"] = [pr.compact(r, 10**12) for r in out["intervals"]]
    return out


def main(folder, targets):
    records = {}
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        pr.build(base, False, probes)
        for d in targets:
            print(d, file=sys.stderr, flush=True)
            records[d] = pr.run(
                base, folder / f"merged-{d}.zst", d, mode=2 if d == 9 else 0
            )
    return certify(records)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--only", type=int, nargs="+", choices=orbits)
    args = p.parse_args()
    print(json.dumps(main(args.folder, args.only or orbits), indent=2))
