"""Simultaneous two-center restrictions and the generic marked test at weight 74."""

import os
import shlex
import subprocess
from pathlib import Path
from random import Random
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np

src = Path(__file__).resolve().parents[1]
col = run_path(str(src / "plane-thirteen-collision" / "check.py"))
glue = run_path(str(src / "plane-thirteen-glue" / "check.py"))
ss = col["ss"]
p = col["p"]
selected = {7: [97], 8: [136, 137], 9: [109, 191], 10: [135]}
counts = {7: 120, 8: 102, 9: 90, 10: 55}
widths = col["widths"]
size = sum(widths)
target = col["target"] + 534


def data(equations, handle):
    rows = 0
    for d, n in counts.items():
        rng = Random(18)
        for _ in range(n):
            V, R = col["coord"](rng, d)
            B = col["evalterms"](d, equations[d], V)
            A = (R.astype(np.int32) @ B % p).astype(np.uint8).reshape(-1, size)
            rows += len(A)
            handle.write(A.tobytes())
            del A, B
        print(
            "generic samples degree count rows per sample",
            d,
            n,
            len(R) * len(equations[d]),
            flush=True,
        )
    return rows


def split(proc):
    off = 0
    total = 0
    E = glue["samples"](330, 42, last=4, degree=41)
    F = glue["samples"](250, 33, last=4, degree=41)
    for d, ((A, B), (C, D)) in enumerate(zip(E, F, strict=True), 1):
        assert A.shape[1] == C.shape[1] == widths[d - 1]
        assert B.shape[1] == 294 and D.shape[1] == 240
        start = total
        remaining = 210 * ss["size"](6, 1, d)
        for v in col["split"](d):
            a = v[:remaining]
            Z = np.zeros((len(a), size + 534), dtype=np.uint8)
            Z[:, off : off + A.shape[1]] = a
            total += len(Z)
            proc.stdin.write(Z.tobytes())
            remaining -= len(a)
            if not remaining:
                break
        assert remaining == 0
        for X, Y, k in [(A, B, size), (C, D, size + 294)]:
            for i in range(0, len(X), 100):
                x = X[i : i + 100]
                Z = np.zeros((len(x), size + 534), dtype=np.uint8)
                Z[:, off : off + X.shape[1]] = x
                Z[:, k : k + Y.shape[1]] = Y[i : i + 100]
                total += len(Z)
                proc.stdin.write(Z.tobytes())
        off += A.shape[1]
        print("split degree rows columns", d, total - start, A.shape[1], flush=True)
    assert off == size
    return total


def rank(exe, handle, extra):
    n = sum(
        ss["size"](6, a, d) * r
        for a, r in enumerate((210, 330, 250), 1)
        for d in range(1, 5)
    )
    assert handle.tell() == size * extra
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{n + extra} {size + 534} {target + 600} {target}\n".encode())
        assert split(proc) == n
        handle.seek(0)
        while buf := handle.read(32 * size):
            A = np.frombuffer(buf, dtype=np.uint8).reshape(-1, size)
            X = np.zeros((len(A), size + 534), dtype=np.uint8)
            X[:, :size] = A
            proc.stdin.write(X.tobytes())
        proc.stdin.close()
        result = int(proc.stdout.read())
        assert proc.wait() == 0
    print("joint rows columns rank", n + extra, size + 534, result)
    print("coefficient dimension upper", target, target - result)
    print("plane upper", 3986 - 534 + target - result)
    assert result == 13364


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert size == 29637 and target == 13432
    equations = col["jet"]["solve"](selected)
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
        with (Path(tmp) / "rows").open("w+b") as handle:
            extra = data(equations, handle)
            rank(exe, handle, extra)


if __name__ == "__main__":
    main()
