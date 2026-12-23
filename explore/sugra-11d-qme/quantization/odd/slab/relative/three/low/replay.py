"""Replay strict degree-three tests at zero or one primary pairing."""

import argparse
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
branch = here.parent / "branch"
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)


def build(name, tmp):
    out = Path(tmp) / name
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-Wall",
            "-Wextra",
            str(here / (name + ".cpp")),
            *blas,
            "-o",
            str(out),
        ],
        cwd=tmp,
        env=env,
        check=True,
    )
    return str(out)


def load(path):
    tests = defaultdict(list)
    rank = defaultdict(int)
    for row in path.read_text().splitlines(keepends=True):
        field = row.split()
        assert field[::2] == ["h", "r", "group", "fresh", "rank", "cumulative"]
        h, s, n, v, total = map(
            int, (field[1], field[3], field[7], field[9], field[11])
        )
        assert 7 <= h <= 8 and 0 <= s < 200 and min(n, v) >= 0
        rank[h, s] += v
        assert total == rank[h, s]
        tests[h, s].append(row)
    return tests, rank


def check(result, expected):
    if result != expected:
        raise RuntimeError("Different rank transcript")
    print(result, end="", flush=True)


def check_subspace(text):
    lines = text.splitlines()
    m, n = map(int, lines[0].split())
    assert (m, n) == (24, 109) and len(lines) == m + 1
    pivots = {}
    for line in lines[1:]:
        row = list(map(int, line.split()))
        assert len(row) == n and all(0 <= x < 17 for x in row)
        for j in range(n):
            x = row[j]
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [y * pow(x, -1, 17) % 17 for y in row]
                break
            row = [(a - x * b) % 17 for a, b in zip(row, pivots[j])]
    assert len(pivots) == m
    return n - m


def run(single=None, joint=None, check_only=False):
    with TemporaryDirectory() as tmp:
        tests, rank = load(here / "diagonal.log")
        incoming, ranks = load(here / "incoming.log")
        assert list(ranks.items()) == [
            ((7, 0), 3452),
            ((7, 10), 29636),
            ((7, 20), 40097),
        ]
        assert sum(ranks.values()) == 73185
        outgoing, counts = load(here / "outgoing.log")
        assert list(counts.items()) == [((8, 0), 4354), ((8, 10), 57029)]
        assert sum(counts.values()) == 61383
        assert rank[8, 0] == counts[8, 0]
        mixed, m = load(here / "mixed.log")
        assert list(m.items()) == [((8, 11), 81330), ((7, 21), 1417), ((8, 21), 4110)]
        assert mixed[8, 11] == tests[8, 11]
        projected = sum(int(row.split()[7]) for row in mixed[8, 21])
        assert projected == 5507
        mixed_rank = m[8, 11] + m[8, 21] + rank[8, 21] - (projected - m[7, 21])
        assert mixed_rank == 268474 == 108160 + 219562 - rank[7, 11] - rank[7, 21]
        incoming_total = [
            sum(n for (h, s), n in rank.items() if h == 7 and s // 100 == r)
            for r in [0, 1]
        ]
        assert incoming_total == [138349, 241821]
        outgoing_zero = (
            sum(counts.values())
            + mixed_rank
            + sum(rank[8, s] for s in (20, 30, 31, 22))
        )
        assert outgoing_zero == 551136
        assert 689605 - (incoming_total[0] + 2) - outgoing_zero == 118
        assert sum(rank[7, s] for s in (0, 10, 20)) == 73183
        for (h, s), rows in tests.items():
            if h == 7:
                (Path(tmp) / f"s{s}.log").write_text("".join(rows))
        directions = (here / "coefficients.log").read_text()
        gain = check_subspace(directions)
        assert gain == 85 and outgoing_zero + gain == 551221
        assert 689605 - 138351 - outgoing_zero - gain == 33
        unit = build("free_check", tmp)
        result = subprocess.check_output([unit], cwd=branch, env=env, text=True)
        check(result, "matched 50 mixed 7\n")
        literal = build("literal", tmp)
        result = subprocess.check_output([literal], cwd=branch, env=env, text=True)
        check(
            result,
            "crossed 318 nonzero 281\ncrossed 310 nonzero 282\ncrossed 316 nonzero 273\n",
        )
        if check_only:
            return
        exe = build("solve", tmp)
        if not joint:
            targets = [single] if single else tests
            for h, s in targets:
                if (h, s) not in tests:
                    raise ValueError(f"No recorded diagonal test for {(h, s)}")
                result = subprocess.check_output(
                    [exe, "single", tmp, str(h), str(s)],
                    cwd=branch,
                    env=env,
                    text=True,
                )
                check(result, "".join(tests[h, s]))
        if single:
            return
        if joint in (None, "incoming"):
            result = subprocess.check_output(
                [exe, "incoming"], cwd=branch, env=env, text=True
            )
            check(result, "".join("".join(rows) for rows in incoming.values()))
        if joint in (None, "alternating"):
            report = Path(tmp) / "directions"
            result = subprocess.check_output(
                [exe, "alternating", tmp, str(report)], cwd=branch, env=env, text=True
            )
            check(
                result,
                "".join("".join(rows) for rows in outgoing.values())
                + "".join("".join(rows) for rows in mixed.values()),
            )
            if directions != report.read_text():
                raise RuntimeError("Different alternating directions")
        if joint in (None, "mixed"):
            result = subprocess.check_output(
                [exe, "mixed", tmp, "0", "5"], cwd=branch, env=env, text=True
            )
            check(result, "".join("".join(rows) for rows in mixed.values()))
        if joint in (None, "outgoing"):
            result = subprocess.check_output(
                [exe, "outgoing", tmp, "0", "1"], cwd=branch, env=env, text=True
            )
            check(result, "".join("".join(rows) for rows in outgoing.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--check", action="store_true")
    options.add_argument("--single", nargs=2, type=int, metavar=("H", "S"))
    options.add_argument(
        "--joint", choices=["incoming", "outgoing", "mixed", "alternating"]
    )
    args = parser.parse_args()
    run(args.single, args.joint, args.check)
