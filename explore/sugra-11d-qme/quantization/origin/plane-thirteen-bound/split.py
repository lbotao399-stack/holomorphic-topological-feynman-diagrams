"""Split-rank upper bounds for the remaining collision multiplicities."""

import os
import shlex
import subprocess
from collections import Counter
from pathlib import Path
from random import Random
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np

src = Path(__file__).resolve().parents[1]
spl = run_path(str(src / "plane-thirteen-five" / "split.py"))
dim = run_path(str(src / "plane-thirteen-74" / "moments.py"))["dim"]
p = spl["p"]


def run(m, d, e, na, exe):
    rng = Random(0)
    target = dim(m, d, e)
    T = spl["tags"](m, d)
    offset = 0
    buckets = {}
    for h, r in Counter(sum(j for i, j in t) for t in T).items():
        g = list(spl["mons"](e - h, m))
        if g:
            buckets[h] = (
                slice(offset, offset + r),
                r,
                np.array(
                    [[v.count(i) for i in range(2, m + 1)] for v in g], dtype=np.int64
                ),
            )
        offset += r
    ncols = sum(r * len(g) for k, r, g in buckets.values())
    splits = [a for a, n in enumerate(na, 1) for _ in range(n)]
    nrows = sum(spl["size"](m, a, d) for a in splits)
    sel = sorted(rng.sample(range(ncols), 58000)) if ncols > 58000 else None
    n = min(58000, ncols)
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{nrows} {n} {target + 400} {target}\n".encode())
        for t in range(0, len(splits), 8):
            seq = [spl["sample"](rng, m, a, d) for a in splits[t : t + 8]]
            w = np.array([x for x, _ in seq])
            f = np.concatenate([h for _, h in seq], axis=0).astype(np.uint16)
            ids = np.repeat(np.arange(len(w)), [len(h) for _, h in seq])
            A = np.empty((len(f), ncols), dtype=np.uint8)
            powers = {}
            for i in range(2, m + 1):
                z = np.ones((len(w), 1 + e // i), dtype=np.int64)
                for j in range(1, z.shape[1]):
                    z[:, j] = z[:, j - 1] * w[:, i] % p
                powers[i] = z
            offset = 0
            for k, _, g in buckets.values():
                vals = np.ones((len(w), len(g)), dtype=np.int64)
                for i in range(2, m + 1):
                    vals = vals * powers[i][:, g[:, i - 2]] % p
                q = (f[:, k, None] * vals[ids, None, :].astype(np.uint16) % p).reshape(
                    len(f), -1
                )
                A[:, offset : offset + q.shape[1]] = q
                offset += q.shape[1]
            assert offset == ncols
            if sel is not None:
                A = A[:, sel]
            proc.stdin.write(A.tobytes())
        proc.stdin.close()
        result = int(proc.stdout.read())
        assert proc.wait() == 0
    print(m, d, e, target, nrows, n, result, target - result, flush=True)
    return target - result


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rank"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O3",
                str(src / "plane-thirteen-74" / "rank.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for e, expected in [
            (41, [50, 152, 324, 411, 348, 208, 53]),
            (42, [53, 164, 354, 455, 384, 228, 60]),
        ]:
            assert [run(5, d, e, (165, 205), exe) for d in range(7)] == expected
        assert [run(6, d, 41, (340, 260, 210), exe) for d in range(7)] == [
            9,
            50,
            294,
            818,
            1482,
            1851,
            1833,
        ]
        assert run(6, 6, 42, (260, 300, 300), exe) == 2085


if __name__ == "__main__":
    main()
