"""Upper prices of the magnitudes of both signs after merging."""

import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
import riesz

here = Path(__file__).resolve().parent


def one(meta, source, exe, tab):
    r = riesz.run(exe, tab, meta["edges"], source)
    for field in [
        "positive",
        "negative",
        "positive_weight",
        "negative_weight",
        "sha256",
    ]:
        assert r[field] == meta[field]
    assert r["expanded_variation"] < 1 << 61
    return {
        k: r[k]
        for k in (
            "sha256",
            "positive" if exe.name == "plus" else "negative",
            "mesh_7",
            "mesh_40",
            "upper96",
            "upper14",
        )
    }


def verify(root, tables, build, only=None, separated=False):
    meta = json.loads(
        (here / ("mesh_cuts.json" if separated else "mesh_total.json")).read_text()
    )
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        exe = build(p)
        tab = p / "prices"
        tables(tab)
        rows = {}
        for j, item in meta.items():
            if only is not None and int(j) not in only:
                continue
            rows[j] = one(item, root / f"{j}.bin.zst", exe, tab)
            print(j, rows[j]["upper14"], file=sys.stderr, flush=True)
    return rows


def cli(tables, build, positive):
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--only", nargs="+", type=int)
    if not positive:
        parser.add_argument("--cuts", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            verify(args.root, tables, build, args.only, not positive and args.cuts),
            indent=2,
        )
    )
