"""Replay the ordered degree-three tests and the bracket with two primary slots."""

import argparse
import os
import subprocess
import sys
from collections import Counter
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
sectors = (200, 210, 211, 220, 221, 222)
bounds = {
    7: (9511, 42930, 24217, 14474, 3903, 0),
    8: (29287, 221531, 214884, 179290, 118525, 3818),
}


def rank(log, h, sector):
    total = 0
    for line in log.splitlines():
        v = line.split()
        assert v[:5] == ["h", str(h), "r", str(sector), "group"]
        assert v[6::2] == ["fresh", "rank", "cumulative"]
        total += int(v[9])
        assert int(v[11]) == total
    return total


def primary():
    rows = (here.parent / "primary.log").read_text().splitlines()
    return "".join(
        line + "\n" for line in rows if line.startswith("3 ") and len(line.split()) == 6
    )


def verify():
    dims = Counter()
    blocks = Counter()
    cut = 0
    totals = Counter()
    for row in (here / "branch.table").read_text().splitlines():
        r, p, q, h, x, u, v, y, d = row.split()
        s = int(r + p + q)
        assert int(d) > 0
        ordinary = "".join(sorted((x + u + v).replace("-", "")))
        totals[r, h, ordinary, y] += int(d)
        if h == "8":
            dims[s] += int(d)
            blocks[s] += 1
            if s == 210 and int(u) >= 5:
                cut += int(d)
    orig = {
        (r, h, x, y): int(d)
        for _, r, h, x, y, d in map(str.split, primary().splitlines())
    }
    assert len(orig) == 403 and totals == orig
    for r, d in enumerate([689605, 1606232, 862378]):
        ids = sorted(s for s in dims if s // 100 == r)
        rows = [f"sector {s} blocks {blocks[s]} independent {dims[s]}" for s in ids]
        assert sum(dims[s] for s in ids) == d
        rows.append(f"primary {r} dimension {d}")
        assert (here / f"span{r}.log").read_text().splitlines() == rows
    assert [dims[s] for s in sectors] == [38806, 264461, 239101, 193764, 122428, 3818]
    assert cut == 4983
    for h, expected in bounds.items():
        for s, d in zip(sectors, expected):
            if d:
                log = (here / f"{'u' if h == 7 else 'o'}{s}.log").read_text()
                assert rank(log, h, s) == d
    start = rank((here / "cut.log").read_text(), 7, 210)
    assert start == 1457
    joined = (here / "link.log").read_text().splitlines(keepends=True)
    assert "".join(joined[:-1]) == (here / "o200.log").read_text()
    assert (
        joined[-1].strip()
        == "joint 200 cut 5 rows 5727 columns 4983 diagonal 3526 augmented 3534 gain 8"
    )
    assert cut - start == 3526
    assert sum(bounds[7]) == 95035 and sum(bounds[8]) == 767335
    assert sum(dims[s] for s in sectors) == sum(bounds[7]) + sum(bounds[8]) + 3534 - (
        cut - start
    )


def replay(tmp, args):
    @cache
    def build(name):
        out = tmp / name
        blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        src = "rank" if name == "incoming" else name
        extra = ["-DINCOMING"] if name == "incoming" else []
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                "-Wall",
                "-Wextra",
                *extra,
                str(here / (src + ".cpp")),
                *blas,
                "-o",
                str(out),
            ],
            cwd=tmp,
            env=env,
            check=True,
        )
        return out

    def run(name, log, *args):
        result = subprocess.check_output(
            [build(name), *map(str, args)], cwd=here, env=env, text=True
        )
        if result != (here / log).read_text():
            raise RuntimeError(f"Replay differs from {log}")
        print(log, "verified", flush=True)

    if args.span is not None:
        run("span", f"span{args.span}.log", args.span)
        return
    if args.single:
        h, s = args.single
        if s not in sectors or h not in bounds or (h, s) == (7, 222):
            raise ValueError("Select a recorded block")
        run("incoming" if h == 7 else "rank", f"{'u' if h == 7 else 'o'}{s}.log", s)
        return
    if args.joint:
        run("both", "both.log")
        run("cut", "cut.log")
        run("link", "link.log")
        return
    verify()
    (tmp / "d3").write_text(primary())
    table = subprocess.check_output([build("branch")], cwd=tmp, env=env, text=True)
    if sorted(table.splitlines()) != sorted(
        (here / "branch.table").read_text().splitlines()
    ):
        raise RuntimeError("Different sample counts")
    run("literal", "literal.log")
    run("both", "both.log")
    run("cut", "cut.log")
    if args.check:
        return
    for r in (2, 0, 1):
        run("span", f"span{r}.log", r)
    for s in sectors:
        if s != 222:
            run("incoming", f"u{s}.log", s)
        if s == 200:
            run("link", "link.log")
        else:
            run("rank", f"o{s}.log", s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--single", type=int, nargs=2, metavar=("H", "SECTOR"))
    group.add_argument("--span", type=int, choices=range(3))
    group.add_argument("--joint", action="store_true")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp), parser.parse_args())
