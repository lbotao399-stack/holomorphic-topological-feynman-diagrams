"""Run exactly the requested nonzero four- and five-spoke first-current graphs."""

import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import shutil

from census import compact, reconstruct
from wheels import binary, calculate, inputs, gi, HERE, complete, Split, First

# The control graphs use the older product formula to keep an independent route.
CONTROLS = {250, 536, 244, 435, 547, 551}


def support():
    table = json.loads((HERE.parent / "kernels.json").read_bytes())
    return {
        v["index"]: (v["classification"], v["core"])
        for v in table
        if v["core"] in {"W4", "W5"}
        and any(int(c.split("/")[0]) for c in v["channels"].values())
    }


def recover(i, r, folder, exe, threads):
    case = folder / str(i)
    g = gi.GeometricPlan(r)
    sampler = (First if i in CONTROLS else Split)(r, threads)
    if not (case / "header.json").exists():
        reconstruct(i, r, g, sampler, folder)
    compact(r, sampler, g, case)
    del g, sampler
    row = calculate(i, r, folder, exe)
    target = case / "wheel.json"
    if target.exists():
        assert json.loads(target.read_text()) == row
    else:
        tmp = target.with_suffix(".tmp")
        tmp.write_text(json.dumps(row, indent=1) + "\n")
        tmp.replace(target)
    return row


def main():
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("indices", nargs="*", type=int)
    p.add_argument("--level", choices=["R1", "R2", "R3"])
    p.add_argument("--wheel", choices=["W4", "W5"])
    p.add_argument("--threads", type=int, choices=range(1, 9), default=1)
    p.add_argument("--stop-file", type=Path)
    p.add_argument("--skip-completed", action="store_true")
    p.add_argument("--min-free-mib", type=int, default=0)
    args = p.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    cs = inputs()
    ids = support()
    assert len(ids) == 303
    targets = sorted(args.indices or ids)
    result = []
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "histogram"
        binary(exe)
        for i in targets:
            level, wheel = ids[i]
            if args.wheel and args.wheel != wheel or args.level and args.level != level:
                continue
            file = args.folder / str(i) / "wheel.json"
            if args.skip_completed and file.exists():
                continue
            if args.stop_file and args.stop_file.exists():
                break
            if shutil.disk_usage(args.folder).free < args.min_free_mib * 2**20:
                break
            print("Starting", level, wheel, i, file=sys.stderr, flush=True)
            r = complete.SeriesReduction(*cs[i])
            row = recover(i, r, args.folder, exe, args.threads)
            print(
                "Completed",
                i,
                row["terms"],
                row["report"]["histograms"],
                file=sys.stderr,
                flush=True,
            )
            result.append(row)
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
