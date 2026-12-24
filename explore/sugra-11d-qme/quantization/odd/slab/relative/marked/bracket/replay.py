"""Verify the four-index and scalar strict bracket matrices and combine the gradient tests."""

import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
gradient = here.parent / "gradient"
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
high = (21, 30, 111, 22, 121, 122)
incoming = (11, 21, 22, 111, 121)


def run(cwd, *args):
    return subprocess.check_output(args, cwd=cwd, env=env)


def build(tmp, name, src, *flags):
    exe = tmp / name
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            *flags,
            here / (src + ".cpp"),
            *blas,
            "-o",
            exe,
        ],
        check=True,
        env=env,
    )
    return exe


def compare(path, content):
    if path.read_bytes() != content:
        raise RuntimeError(f"Mismatch of {path.relative_to(here.parent)}")
    print(path.relative_to(here.parent), "verified", flush=True)


def tables(tmp):
    source = run(tmp, sys.executable, "-IB", here / "table.py").splitlines(
        keepends=True
    )
    exe = build(tmp, "branch", "branch")
    for n in (4, 5):
        (tmp / f"d{n}").write_bytes(
            b"".join(row for row in source if row.startswith(f"{n} ".encode()))
        )
        compare(here / f"m{n}" / "branch.table", run(tmp, exe, str(n)))


def calculate(tmp, n, part):
    data = here / f"m{n}"
    flags = [] if n == 4 else ["-DSCALARJET"]
    shutil.copyfile(data / "branch.table", tmp / "branch.table")

    def verify(log, exe, *args):
        out = run(tmp, exe, *map(str, args))
        compare(data / log, out)
        (tmp / log).write_bytes(out)

    if part in ("all", "basis"):
        for name in ("bases", "trial"):
            verify(name + ".log", build(tmp, name, name, *flags))
    if part in ("all", "coupled"):
        couple = build(tmp, "couple", "couple", *flags)
        verify("incoming.log", couple, n + 3, 2)
        if n == 4:
            verify("outgoing.log", couple, 8, 1)
            verify("match8.log", build(tmp, "match", "match"), 10, 20, 8, 8)
        else:
            verify("pure10.log", build(tmp, "pure10", "pure10", *flags))
    if part in ("all", "diagonal"):
        inc = build(tmp, "inc", "diagonal", "-DINCOMING", *flags)
        diag = build(tmp, "diag", "diagonal", *flags)
        for sec in incoming:
            verify(f"u{sec}.log", inc, sec, 4500, 400)
        for sec in (*high, *((11, 20) if n == 4 else ())):
            verify(f"o{sec}.log", diag, sec, 7000, 400)


def single(path, h, sec):
    width = rank = 0
    for line in path.read_text().splitlines():
        t = line.split()
        if not t or t[0] != "h" or int(t[3]) != sec:
            continue
        assert int(t[1]) == h and t[::2] == [
            "h",
            "r",
            "group",
            "fresh",
            "rank",
            "cumulative",
        ]
        add, inc, acc = map(int, t[7::2])
        assert add >= 0 and inc >= 0
        width += add
        rank += inc
        assert rank == acc and rank <= width
    assert width
    return width, rank


def ranks(n):
    data = here / f"m{n}"
    dims = Counter()
    for line in (data / "branch.table").read_text().splitlines():
        r, p, q, h, x, u, v, y, d = line.split()
        assert int(h) == len("".join(z for z in (x, u, v, y) if z != "-"))
        dims[int(h), int(r + p + q)] += int(d)
    recorded = Counter()
    for line in (data / "bases.log").read_text().splitlines():
        t = line.split()
        assert t[::2] == ["h", "sector", "profiles", "rank"]
        recorded[int(t[1]), int(t[3])] = int(t[-1])
    mid = n + 4
    assert recorded == {k: v for k, v in dims.items() if k[0] in (mid - 1, mid)}
    cols = defaultdict(Counter)
    for sec in (0, 10, 20, 11, *high):
        size = cols[sec]["middle"] = dims[mid, sec]
        if dims[mid - 1, sec]:
            name = f"u{sec}.log" if sec in incoming else "incoming.log"
            width, lower = single(data / name, mid - 1, sec)
            assert width == dims[mid - 1, sec]
            cols[sec]["in"] = lower
        if n == 4 and sec in (0, 10):
            path = data / "outgoing.log"
        elif n == 5 and sec == 0:
            row = (gradient / "gradient.log").read_text().splitlines()[2].split()
            assert row[:5] == ["five-index", "rows", "2064", "columns", "3223"]
            cols[sec]["out"] = int(row[-1])
            continue
        elif n == 5 and sec in (10, 20, 11):
            path = (data if sec == 10 else gradient) / f"pure{sec}.log"
        else:
            path = data / f"o{sec}.log"
        width, rank = single(path, mid, sec)
        assert width == size - int(n == 5 and sec == 10)
        cols[sec]["out"] = rank
    for sec in high:
        c = cols[sec]
        assert c["in"] + c["out"] == c["middle"]
    return tuple(sum(c[k] for c in cols.values()) for k in ("middle", "in", "out"))


def check():
    current, scalar = ranks(4), ranks(5)
    assert current == (465380, 54158, 411220)
    assert scalar == (197563, 47719, 149725)
    assert (here / "m4/match8.log").read_text().splitlines()[
        -1
    ] == "low 10 high 20 rank 2049 diagonal 2047 gain 2"
    assert current[0] == current[1] + current[2] + 2
    assert (gradient / "gradient.log").read_text().splitlines() == [
        "four-index rows 9515 columns 11594 rank 8180",
        "divergences 2347 complement 282 with boundaries 2398 upper 231",
        "five-index rows 2064 columns 3223 rank 1483",
        "gradient and four-index 8182 balanced 232 joint 9897",
        "net scalar rank 1486 residual 0",
    ]
    for name in ("transverse", "pair"):
        subprocess.run(
            [sys.executable, "-IB", gradient / (name + ".py"), "--check"],
            check=True,
            env=env,
        )
    extra = 9897 - 231 - 8180 - 1483 + (170 - 83) + (2583 - 2580) + 10 + 18
    assert extra == 121
    dim, lower, upper = [i + j for i, j in zip(current, scalar, strict=True)]
    assert dim == 662943 and lower == 101877 and upper + extra == 561066
    assert dim == lower + upper + extra
    print("Four-index", current, "separate gain", 2)
    print("Scalar", scalar, "joint gain", extra)
    print("Joint ranks", lower, upper + extra, "middle", dim)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check saved ranks and recompute the small pairing matrices",
    )
    parser.add_argument(
        "--part",
        choices=["all", "tables", "basis", "coupled", "diagonal"],
        default="all",
    )
    args = parser.parse_args()
    check()
    if not args.check:
        with TemporaryDirectory() as name:
            root = Path(name)
            if args.part in ("tables", "all"):
                tables(root)
            if args.part != "tables":
                for n in (4, 5):
                    tmp = root / f"m{n}"
                    tmp.mkdir()
                    if n == 4:
                        rows = (
                            (here / "m4/incoming.log")
                            .read_bytes()
                            .splitlines(keepends=True)
                        )
                        (tmp / "u20.log").write_bytes(
                            b"".join(r for r in rows if r.split()[3] == b"20")
                        )
                    calculate(tmp, n, args.part)
