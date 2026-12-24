"""Recompute the two transverse sectors of the coupled bracket over F_17."""

import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
bracket = here.parent / "bracket"
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]


def profile(path, sector):
    dims = defaultdict(Counter)
    for line in (path / "branch.table").read_text().splitlines():
        r, p, q, h, x, u, v, y, n = line.split()
        if int(r + p + q) == sector:
            assert len((x + u + v + y).replace("-", "")) == int(h)
            dims[int(h)][u + "/" + v + "/" + y] += int(n)
    return dims


def ordered(name):
    u, v, y = name.split("/")

    def numbers(text):
        return [int(i, 16) for i in text if i != "-"]

    return (
        sum(numbers(u + v + y)),
        sum(numbers(v + y)),
        sum(numbers(y)),
        numbers(u + v + y),
    )


def ordinary(path, h, sector, dims):
    ranks = Counter()
    counts = Counter()
    for line in path.read_text().splitlines():
        row = line.split()
        if int(row[3]) != sector:
            continue
        assert row[::2] == ["h", "r", "group", "fresh", "rank", "cumulative"]
        assert int(row[1]) == h
        name = row[5].split(".")[0]
        fresh, rank, cumulative = map(int, row[7::2])
        assert fresh >= 0 and rank >= 0
        ranks[name] += rank
        counts[name] += fresh
        assert sum(ranks.values()) == cumulative <= sum(counts.values())
    assert +counts == dims
    return ranks


def incoming(sector):
    return "u11.log" if sector == 11 else "incoming.log"


def deficit():
    path = bracket / "m4"
    debt = 0
    for sector in [0, 10]:
        dims = profile(path, sector)
        debt += sum(dims[8].values())
        for name, h in [("incoming.log", 7), ("outgoing.log", 8)]:
            debt -= sum(ordinary(path / name, h, sector, dims[h]).values())
    assert debt == 2
    return debt


def current(sector):
    path = bracket / "m4"
    dims = profile(path, sector)
    previous = ordinary(path / incoming(sector), 7, sector, dims[7])
    targets = defaultdict(list)
    for line in (path / "branch.table").read_text().splitlines():
        r, p, q, h, _, u, v, y, n = line.split()
        if int(r + p + q) == sector and h == "9":
            targets[u + "/" + v + "/" + y].append(int(n))
    order = sorted(set(dims[8]) | set(targets), key=ordered)
    data = (here / f"dual{sector}.log").read_text().splitlines()
    assert len(data) == 1 + len(order)
    left = width = total = 0
    for line, group in zip(data[:-1], order, strict=True):
        n = dims[8][group]
        bound = max(128, n - previous[group] + 520 + n // 25)
        sizes = targets[group]
        add = sum(min(d + 12, bound * d // sum(sizes) + 32) for d in sizes)
        rank = int(line.split()[9])
        assert 0 <= rank <= min(n, left + add)
        left = min(640, left + add - rank)
        assert line == (
            f"sector {sector} group {group} current {n} probes {add} "
            f"rank {rank} left {left}"
        )
        width += add
        total += rank
    assert data[-1] == f"functionals {left} probes {width}"
    assert total + sum(previous.values()) == sum(dims[8].values())
    return total, width, left


def image(sector, cols):
    data = (here / f"G{sector}.log").read_text().splitlines()
    m, n = map(int, data[0].split())
    assert len(data) == m + 1 and n == cols
    pivots = {}
    for line in data[1:]:
        row = list(map(int, line.split()))
        assert len(row) == n and min(row) >= 0 and max(row) < 17
        for j in range(n):
            value = row[j]
            if value and j not in pivots:
                pivots[j] = [x * pow(value, -1, 17) % 17 for x in row]
                break
            if value:
                row = [(x - value * y) % 17 for x, y in zip(row, pivots[j], strict=True)]
    rank = len(pivots)
    literal = {
        20: "checked 770 nonzero 413 vertical 230",
        11: "checked 918 nonzero 424 vertical 210",
    }
    assert (here / f"pair{sector}.log").read_text().splitlines() == [
        literal[sector],
        f"gradient {sector} rows {m} cols {n} rank {rank}",
    ]
    return m, rank


def check(sector):
    total, width, cols = current(sector)
    path = bracket / "m5"
    dims = profile(path, sector)
    size = sum(dims[9].values())
    inc = sum(ordinary(path / incoming(sector), 8, sector, dims[8]).values())
    out = sum(ordinary(here / f"pure{sector}.log", 9, sector, dims[9]).values())
    rows, rank = image(sector, cols)
    debt = deficit() if sector == 20 else 0
    assert size + debt == inc + out + rank
    print(
        f"0{sector} current {total} on {width} probes, gradient {rows} x {cols} rank {rank}",
        flush=True,
    )
    print(
        f"0{sector} residual {size} + {debt} - {inc} - {out} - {rank} = 0", flush=True
    )


def build(tmp, name):
    exe = tmp / name
    source = (bracket if name == "standalone" else here) / (name + ".cpp")
    flags = ["-DSCALARJET"] if name == "standalone" else []
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-Wall",
            "-Wextra",
            "-O3",
            *flags,
            str(source),
            *blas,
            "-o",
            str(exe),
        ],
        check=True,
        cwd=tmp,
        env=env,
    )
    return exe


def replay(tmp, sector):
    def prepare(name):
        path = bracket / name
        shutil.copyfile(path / "branch.table", tmp / "branch.table")
        shutil.copyfile(path / incoming(sector), tmp / "incoming.log")

    def run(log, *args):
        out = subprocess.check_output(list(map(str, args)), cwd=tmp, env=env)
        if out != (here / f"{log}{sector}.log").read_bytes():
            raise RuntimeError(f"Different {log} ranks for sector {sector}.")

    prepare("m5")
    run("pure", tmp / "standalone", sector)
    prepare("m4")
    current = tmp / f"dual{sector}.bin"
    scalar = tmp / f"kernel{sector}.bin"
    values = tmp / f"G{sector}.log"
    run("dual", tmp / "pair", "current", sector, current)
    run("pair", tmp / "pair", "gradient", sector, current, scalar, values)
    if values.read_bytes() != (here / values.name).read_bytes():
        raise RuntimeError(f"Different gradient matrix for sector {sector}.")
    print(f"0{sector} all tests and gradient entries reproduced", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sector", type=int, choices=(20, 11))
    parser.add_argument(
        "--check",
        action="store_true",
        help="Read transcripts and compute matrix ranks only.",
    )
    args = parser.parse_args()
    sectors = [args.sector] if args.sector else [20, 11]
    for sector in sectors:
        check(sector)
    if not args.check:
        with TemporaryDirectory() as directory:
            tmp = Path(directory)
            build(tmp, "standalone")
            build(tmp, "pair")
            for sector in sectors:
                replay(tmp, sector)
