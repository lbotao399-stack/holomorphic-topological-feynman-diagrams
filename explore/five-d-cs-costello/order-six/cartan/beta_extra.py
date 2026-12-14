"""Beta lower prices on the 23 other signed cut disks."""

import argparse
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from beta_merge import build, terms, here


def verify(base, only=None):
    meta = json.loads((here / "mesh_extra.json").read_text())
    out = {}
    with TemporaryDirectory() as d:
        exe, tab = build(Path(d))
        for i, row in meta.items():
            if only is not None and int(i) not in only:
                continue
            q = terms(base / f"{i}.bin.zst", row["edges"], exe, tab)
            assert q["sha256"] == row["sha256"] and q["negative"] == row["negative"]
            out[i] = q
            print(i, q["lower20"], file=sys.stderr, flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("--only", nargs="+", type=int)
    args = parser.parse_args()
    print(json.dumps(verify(args.path, args.only), indent=2))
