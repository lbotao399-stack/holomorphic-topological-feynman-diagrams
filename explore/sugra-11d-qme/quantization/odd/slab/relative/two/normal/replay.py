"""Strict degree-two symbol on all polarizations, including both joint tests."""

import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
sectors = (1, 11, 21, 2, 12, 22, 13, 101, 111, 121, 102, 112, 113, 202, 212, 213)
incoming = tuple(a for a in sectors if a not in (22, 121, 213))
diagonal = tuple(a for a in sectors if a not in (1, 11, 101))


def totals(path, h, a):
    count = rank = 0
    seen = set()
    for line in path.read_text().splitlines():
        t = line.split()
        assert t[::2] == ["h", "r", "group", "fresh", "rank", "cumulative"]
        assert int(t[1]) == h and int(t[3]) == a and t[5] not in seen
        seen.add(t[5])
        fresh, inc, acc = map(int, t[7::2])
        assert fresh >= 0 and inc >= 0
        count += fresh
        rank += inc
        assert rank == acc
    return count, rank


def check():
    dims = Counter()
    first = Counter()
    assert sorted(sectors, key=lambda s: (s // 100, s % 10, s // 10 % 10)) == list(
        sectors
    )
    for line in (here / "branch.table").read_text().splitlines():
        r, p, q, h, x, u, v, y, d = line.split()
        a = int(r + p + q)
        letters = [s.replace("-", "") for s in (x, u, v, y)]
        assert list(map(len, letters[1:])) == list(map(int, (p, q, r)))
        assert len("".join(letters)) == int(h)
        assert sum(map(int, "".join(letters))) == 16 and int(d) > 0
        dims[int(h), a] += int(d)
        if int(h) == 8 and a == 111:
            first[sum(map(int, "".join(letters[1:])))] += int(d)
    assert {x: d for x, d in first.items() if x >= 10} == {10: 7417, 11: 883}
    assert set(sectors) == {a for h, a in dims if h == 8 and a % 10}
    assert sum(dims[8, a] for a in (0, 10, 20)) == 155542
    plane = here.parent / "planes"
    for name, expected in (("incoming", 32166), ("outgoing", 123376)):
        lines = (plane / f"{name}.log").read_text().splitlines()
        rank = sum(int(l.split()[9]) for l in lines if l.startswith("h "))
        if name == "outgoing":
            assert lines[-1] == "bracket 8 rank 123376"
            rank += int(lines[-2].split()[-1])
        assert rank == expected
    dim, lower, upper = 155542, 32166, 123376
    debt = Counter()
    for a in sectors:
        i = j = 0
        if a in incoming:
            n, i = totals(here / f"u{a}.log", 7, a)
            assert n == dims[7, a]
        else:
            assert not dims[7, a]
        name = {1: "base1", 101: "base101", 11: "joint11"}.get(a, f"o{a}")
        width, j = totals(here / f"{name}.log", 8, a)
        m = dims[8, a]
        assert width == m - (a == 111)
        dim += m
        lower += i
        upper += j
        debt[a] = m - i - j
        print(f"{a:03d} {m:6d} {i:5d} {j:6d}")
    assert +debt == {1: 34, 101: 2} and -debt == {11: 34}
    matched = (here / "fixed111.log").read_text().splitlines()
    assert matched[:2] == (here / "o111.log").read_text().splitlines()[:2]
    assert matched[2:] == [
        "cut 10 candidates 8300 rows 4562",
        "low 101 high 111 rank 4293 diagonal 4291 gain 2",
    ]
    assert sum(int(t.split()[7]) for t in matched[:2]) == first[10] + first[11]
    assert int(matched[1].split()[-1]) == 4291
    upper += 4293 - 4291
    assert (dim, lower, upper) == (2972197, 359727, 2612470)
    assert dim - lower - upper == 0
    print(f"full symbol {dim} = {lower} + {upper}", flush=True)


def run(tmp, *cmd):
    return subprocess.check_output(cmd, cwd=tmp, env=env)


def compile_cpp(tmp, src, name, *flags):
    exe = tmp / name
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++20",
            *flags,
            here / (src + ".cpp"),
            *blas,
            "-o",
            exe,
        ],
        check=True,
        env=env,
        cwd=tmp,
    )
    return exe


def compare(name, raw):
    if (here / name).read_bytes() != raw:
        raise RuntimeError("mismatch " + name)
    print("verified", name, flush=True)


def tables(tmp):
    entries = (
        run(tmp, sys.executable, "-IB", here.parent.parent / "dimensions.py")
        .decode()
        .splitlines()
    )
    data = []
    total = 0
    for line in entries:
        d, h, x, n = line.split()
        if d == "2" and h in ("7", "8", "9"):
            data.append(f"2 0 {h} {x} - {n}\n")
            if h == "8":
                total += int(n)
    assert total == 2972197
    (tmp / "d2").write_text("".join(data))
    compare("branch.table", run(tmp, compile_cpp(tmp, "branch", "branch", "-ftrapv")))


def tests(tmp):
    for case in ("trial", "diagonal"):
        exe = compile_cpp(tmp, case, case, "-ftrapv")
        compare(case + ".log", run(tmp, exe))


def ranks(tmp, part):
    def verify(name, exe, *args):
        raw = run(tmp, exe, *map(str, args))
        compare(name + ".log", raw)
        (tmp / (name + ".log")).write_bytes(raw)

    for a in incoming:
        shutil.copyfile(here / f"u{a}.log", tmp / f"u{a}.log")
    if part in ("incoming", "all"):
        inc = compile_cpp(tmp, "solve", "incoming", "-DINCOMING")
        for a in incoming:
            verify(f"u{a}", inc, a, 4500, 400)
    if part in ("joint", "all"):
        joint = compile_cpp(tmp, "joint", "joint")
        for a in (101, 1):
            verify(f"base{a}", joint, a)
        verify("fixed111", compile_cpp(tmp, "match", "match"), 101, 111, 10, 6)
        verify("joint11", joint, 1, 11)
    if part in ("outgoing", "all"):
        diag = compile_cpp(tmp, "solve", "outgoing")
        for a in diagonal:
            verify(f"o{a}", diag, a, 7000, 400)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--part",
        choices=("tables", "literal", "incoming", "outgoing", "joint", "all"),
        default="all",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check the stored rank arithmetic without rebuilding the large matrices",
    )
    args = parser.parse_args()
    if args.check or args.part == "all":
        check()
    if not args.check:
        with TemporaryDirectory() as root:
            tmp = Path(root)
            shutil.copyfile(here / "branch.table", tmp / "branch.table")
            if args.part in ("tables", "all"):
                tables(tmp)
            if args.part in ("literal", "all"):
                tests(tmp)
            if args.part not in ("literal", "tables"):
                ranks(tmp, args.part)
