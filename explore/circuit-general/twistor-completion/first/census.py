"""All historical nontrivial R1 twistor graphs whose series-parallel scalar core is K4."""

import argparse, gzip, json, sys, os
from pathlib import Path
from hashlib import sha256
from math import prod
import numpy as np
from moments import HERE, inputs, complete, gi, First, setup, reconstruct
from channels import calculate


def selected():
    kernels = json.loads((HERE.parent / "kernels.json").read_text())
    keys = [
        v["index"]
        for v in kernels
        if v["core"] == "K4"
        and v["classification"] == "R1"
        and any(int(c.split("/")[0]) for c in v["channels"].values())
    ]
    assert len(keys) == 121
    return keys


def compact(r, s, g, case):
    # Each residue is recoverable from the final signed coefficients.
    header = json.loads((case / "header.json").read_text())
    preliminary = setup(r, g, s)
    for k, v in json.loads(json.dumps(preliminary)).items():
        assert header[k] == v
    data = gzip.decompress((case / "all.txt.gz").read_bytes())
    assert sha256(data).hexdigest() == header["numerator_sha256"]
    D = header["denominator"]
    H = int(header["bound"])
    assert prod(header["primes"]) > 2 * H
    acc = np.array(
        [list(map(int, line.split())) for line in data.splitlines()], dtype=object
    )
    assert acc.shape == (len(g.indices), 7) and np.max(np.abs(acc)) <= H
    fingerprint = sha256(json.dumps(preliminary, sort_keys=True).encode()).hexdigest()
    files = []
    for prime in header["primes"]:
        path = case / f"{fingerprint}-{prime}.npy"
        if not path.exists():
            continue
        assert (
            sha256(path.read_bytes()).hexdigest()
            == path.with_suffix(".sha256").read_text()
        )
        v = np.load(path, allow_pickle=False)
        assert np.array_equal(acc % prime, (v * (D % prime)) % prime)
        files.extend([path, path.with_suffix(".sha256")])
    for p in files:
        p.unlink()


def run():
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stop", type=int, default=555)
    p.add_argument("--stop-file", type=Path)
    p.add_argument("--threads-file", type=Path)
    p.add_argument("--compact", action="store_true")
    args = p.parse_args()
    cases = inputs()
    tables = []
    for i in selected():
        if not args.start <= i < args.stop:
            continue
        if args.stop_file and args.stop_file.is_file():
            return
        case = args.folder / str(i)
        jobs = args.threads
        if args.threads_file and args.threads_file.is_file():
            jobs = int(args.threads_file.read_text())
        assert 1 <= jobs <= 8
        print(f"checking {i} on {jobs} threads", file=sys.stderr, flush=True)
        r = complete.SeriesReduction(*cases[i])
        if not (case / "header.json").exists():
            g = gi.GeometricPlan(r)
            s = First(r, jobs)
            reconstruct(i, r, g, s, args.folder)
            del g, s
        row = calculate(i, r, args.folder)
        target = case / "channels.json"
        if target.exists():
            assert row == json.loads(target.read_text())
        else:
            tmp = target.with_suffix(".tmp")
            tmp.write_text(json.dumps(row, indent=1) + "\n")
            tmp.replace(target)
        if args.compact:
            g = gi.GeometricPlan(r)
            compact(r, First(r, 1), g, case)
            del g
        print(
            f"completed {i} {row['terms']} terms {row['cotrees']} trees",
            file=sys.stderr,
            flush=True,
        )
        tables.append(row)
    print(json.dumps(tables, indent=1))


if __name__ == "__main__":
    run()
