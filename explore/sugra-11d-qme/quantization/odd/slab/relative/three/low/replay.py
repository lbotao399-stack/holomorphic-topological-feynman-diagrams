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


def coefficients(text, size):
    lines = text.splitlines()
    m, n = map(int, lines[0].split())
    assert (m, n) == (size, 109) and len(lines) == m + 1
    rows = [list(map(int, line.split())) for line in lines[1:]]
    for row in rows:
        assert len(row) == n and all(0 <= x < 17 for x in row)
    return rows


def row_rank(rows):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            x = row[j]
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [y * pow(x, -1, 17) % 17 for y in row]
                break
            row = [(a - x * b) % 17 for a, b in zip(row, pivots[j])]
    return len(pivots)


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
        primary, primary_rank = load(here / "primary.log")
        assert list(primary_rank.items()) == [((8, 100), 25068), ((8, 110), 254636)]
        assert primary_rank[8, 100] == rank[8, 100]
        assert (
            37669 + 335032 - rank[7, 100] - rank[7, 110] - sum(primary_rank.values())
            == 53
        )
        extension, stepped = load(here / "extension.log")
        assert list(stepped.items()) == [((8, 120), 373770)]
        steps = (here / "primary-steps.log").read_text()
        primary_coefficients = (here / "primary-coefficients.log").read_text()
        survivors = coefficients(primary_coefficients, 56)
        extra_one = 109 - row_rank(survivors)
        assert extra_one == 53
        increments = []
        old = 0
        for trace, base in zip(steps.splitlines(), extension[8, 120]):
            group, gain = trace.split()
            gain = int(gain)
            assert group == base.split()[5] and gain >= old
            if gain > old:
                increments.append((group, gain - old))
            old = gain
        assert len(steps.splitlines()) == 46
        assert increments == [
            ("35/-/1", 1),
            ("26/-/1", 2),
            ("17/-/1", 1),
            ("11/-/6", 8),
            ("25/-/1", 3),
            ("16/-/1", 38),
        ]
        assert old == extra_one
        assert sum(int(row.split()[7]) for row in extension[8, 120][:46]) == 73370
        assert int(extension[8, 120][45].split()[-1]) == 48014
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
        assert rank[7, 121] + rank[8, 121] == 392205
        assert rank[7, 122] + rank[8, 122] == 27507
        assert rank[8, 130] == 36243
        assert rank[8, 111] == 285621
        high, overlap = load(here / "primary-mixed.log")
        assert list(overlap.items()) == [((8, 121), 396)]
        size_high = sum(int(row.split()[7]) for row in high[8, 121])
        assert size_high == 395
        gain_high = overlap[8, 121] - size_high
        assert gain_high == 1
        assert (
            341881 + 392205
            == rank[7, 111] + rank[7, 121] + rank[8, 111] + rank[8, 121] + gain_high
        )
        total1 = (
            gain_high
            + sum(primary_rank.values())
            + stepped[8, 120]
            + extra_one
            + sum(rank[8, s] for s in (111, 121, 122, 130))
        )
        assert 1606232 - incoming_total[1] - total1 == 0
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
        alternate = coefficients(directions, 24)
        gain = 109 - row_rank(alternate)
        assert gain == 85 and outgoing_zero + gain == 551221
        assert 689605 - 138351 - outgoing_zero - gain == 33
        coupled, joined = load(here / "coupled.log")
        assert list(joined.items()) == [((8, 20), 131137)]
        matched = (here / "matched.log").read_text()
        all_u = coefficients(matched, 43)
        assert row_rank(all_u) == 16
        step = row_rank(all_u + alternate) - row_rank(alternate)
        assert step == 3
        joint_zero = outgoing_zero - rank[8, 20] + joined[8, 20] + step
        assert joint_zero == 551232
        assert 689605 - 138351 - joint_zero == 22
        projection = (here / "highest.log").read_text()
        counters = [line.split() for line in projection.splitlines()]
        assert len(counters) == 2
        assert counters[0] == [
            "sector",
            "30",
            "blocks",
            "14",
            "columns",
            "3594",
            "rows",
            "5718",
        ]
        assert counters[1][::2] == ["basis", "rank", "appended", "joint", "gain"]
        basis, standard, appended, combined, added = map(int, counters[1][1::2])
        assert (basis, standard, appended) == (3594, 3049, len(all_u) - step)
        assert combined == 3068 and added == combined - standard == 19
        assert (
            joint_zero + added == 551251 and 689605 - 138351 - joint_zero - added == 3
        )
        quotient = (here / "quotient.log").read_text()
        records = [x.split() for x in quotient.splitlines()]
        assert len(records) == 5 and records[0] == counters[0]
        assert all(
            row[::2] == ["sector", "blocks", "columns", "rows"] for row in records[:3]
        )
        values = [list(map(int, row[1::2])) for row in records[:3]]
        assert values == [
            [30, 14, 3594, 5718],
            [11, 14, 5163, 3861],
            [21, 16, 5507, 6939],
        ]
        assert records[3][::2] == ["symmetric", "rows", "rank", "extra"]
        assert list(map(int, records[3][1::2])) == [basis, 5718, standard, added]
        assert records[4][::2] == counters[1][::2]
        n, ordinary, number, total, extra = map(int, records[4][1::2])
        assert n == sum(row[2] for row in values) == 14264
        assert sum(row[3] for row in values) == 16518
        assert (ordinary, number, total, extra) == (10019, appended, 10040, 21)
        assert total == ordinary + extra and joint_zero + extra == 551253
        assert 689605 - 138351 - joint_zero - extra == 1
        primary_coupling = (here / "crossing.log").read_text()
        fields = primary_coupling.split()
        assert fields[::2] == [
            "ordinary",
            "unchanged",
            "appended",
            "remaining",
            "joint",
        ]
        main_rows, unchanged, width, survive, joined_rows = map(int, fields[1::2])
        assert (main_rows, unchanged, width, survive) == (
            primary_rank[8, 100],
            66,
            110,
            109,
        )
        increment = joined_rows - main_rows
        assert increment == width - survive == 1
        total_in = incoming_total[0] + 2 + incoming_total[1]
        total_out = joint_zero + extra + total1 + increment
        assert sum(int(row.split()[7]) for row in tests[8, 111]) == 341881
        assert sum(int(row.split()[7]) for row in extension[8, 120]) == 435695
        assert rank[7, 120] + stepped[8, 120] == 435695
        assert total1 == 1364411
        assert total_in == 380172
        assert total_out == 1915665
        assert total_in + total_out == 2295837
        assert (
            689605 + 1606232 - total_in - total_out
            == 1606232 - incoming_total[1] - total1
        )
        unit = build("free_check", tmp)
        result = subprocess.check_output([unit], cwd=branch, env=env, text=True)
        check(result, "matched 50 mixed 7\n")
        literal = build("literal", tmp)
        result = subprocess.check_output([literal], cwd=branch, env=env, text=True)
        check(
            result,
            "crossed 318 nonzero 281\ncrossed 310 nonzero 282\ncrossed 316 nonzero 273\ncrossed 84 nonzero 79\ncrossed 346 nonzero 304\n"
            "crossed 336 nonzero 278\ncrossed 340 nonzero 318\ncrossed 230 nonzero 203\ncrossed 334 nonzero 295\ncrossed 340 nonzero 279\n"
            "crossed 38 nonzero 34\ncrossed 46 nonzero 34\n",
        )
        if check_only:
            return
        exe = build("solve", tmp)
        if not joint:
            targets = [single] if single else tests
            for h, s in targets:
                if not single and (h, s) == (8, 111):
                    continue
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
        if joint in (None, "alternating", "coupled", "highest", "quotient"):
            report = Path(tmp) / "directions"
            matched_report = Path(tmp) / "matched"
            last = Path(tmp) / "highest"
            mode = joint or "quotient"
            command = [exe, mode, tmp, str(report)]
            expected = "".join("".join(rows) for rows in outgoing.values()) + "".join(
                "".join(rows) for rows in mixed.values()
            )
            if mode in ("coupled", "highest", "quotient"):
                command.append(str(matched_report))
                expected += "".join(coupled[8, 20])
            if mode in ("highest", "quotient"):
                command.append(str(last))
            result = subprocess.check_output(command, cwd=branch, env=env, text=True)
            check(result, expected)
            if directions != report.read_text():
                raise RuntimeError("Different alternating directions")
            if mode == "quotient" and quotient != last.read_text():
                raise RuntimeError("Different complete projected matrix")
            if mode == "highest" and projection != last.read_text():
                raise RuntimeError("Different highest-excess projection")
            if (
                mode in ("coupled", "highest", "quotient")
                and matched != matched_report.read_text()
            ):
                raise RuntimeError("Different all-u directions")
        if joint in (None, "mixed"):
            result = subprocess.check_output(
                [exe, "mixed", tmp, "0", "5"], cwd=branch, env=env, text=True
            )
            check(result, "".join("".join(rows) for rows in mixed.values()))
        if joint in (None, "crossing"):
            result = subprocess.check_output(
                [exe, "crossing", tmp], cwd=branch, env=env, text=True
            )
            check(
                result,
                "".join("".join(rows) for rows in outgoing.values())
                + 2 * "".join(primary[8, 100])
                + primary_coupling,
            )
        if joint in (None, "primary-mixed"):
            result = subprocess.check_output(
                [exe, "mixed", tmp, "1", "6"],
                cwd=branch,
                env=env,
                text=True,
            )
            check(result, "".join(tests[8, 111]) + "".join(high[8, 121]))
        if joint in (None, "extended"):
            report = Path(tmp) / "extra"
            progress = Path(tmp) / "progress"
            result = subprocess.check_output(
                [exe, "extended", tmp, str(report), str(progress)],
                cwd=branch,
                env=env,
                text=True,
            )
            check(
                result,
                "".join("".join(rows) for rows in primary.values())
                + "".join(extension[8, 120]),
            )
            if (
                report.read_text() != primary_coefficients
                or progress.read_text() != steps
            ):
                raise RuntimeError("Different primary extension coefficients")
        if joint == "primary":
            result = subprocess.check_output(
                [exe, "outgoing", tmp, "1", "1"], cwd=branch, env=env, text=True
            )
            check(result, "".join("".join(rows) for rows in primary.values()))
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
        "--joint",
        choices=[
            "incoming",
            "outgoing",
            "mixed",
            "alternating",
            "primary",
            "extended",
            "primary-mixed",
            "crossing",
            "coupled",
            "highest",
            "quotient",
        ],
    )
    args = parser.parse_args()
    run(args.single, args.joint, args.check)
