"""Replay the degree-four ranks by primary and secondary marked counts."""

import argparse
import os
import runpy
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


def run(exe, h, r, s, layout=False):
    args = [exe, str(h), str(r), str(s)]
    if layout:
        args.append("--layout")
    return subprocess.run(
        args,
        cwd=here,
        env=env,
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    ).stdout


def replay_shapes(exe, table, r, s, only=None):
    lines = [x for x in table[r, s] if only is None or x.split()[3] in only]
    labels = [x.split()[3] for x in lines]
    assert labels and (not only or set(labels) == set(only))
    result = subprocess.run(
        [exe, str(r), str(s), *labels],
        cwd=here,
        env=env,
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    if result.stdout != "".join(lines):
        raise RuntimeError(f"Scalar tests differ for {(r, s)}")
    print(result.stdout, end="", flush=True)


def audit_transcript(blocks, ranks):
    """Check every direct sum and disjointness of the scalar weighting."""
    module = runpy.run_path(str(here / "multiplicities.py"))
    dimensions = Counter()
    for line in (here.parent / "secondary").read_text().splitlines():
        r, s, h, _x, _z, _y, n = line.split()
        if int(h) == 8:
            dimensions[int(r), int(s)] += int(n)
    assert set(blocks) == {
        (h, r, s) for h in (7, 8) for r in range(3) for s in range(4)
    }
    totals = Counter()
    mixed = set()
    for (h, r, s), rows in blocks.items():
        rank = 0
        for line in rows:
            words = line.split()
            if words[6] == "empty":
                assert (h, r, s) == (7, 2, 3) and len(rows) == 1
                continue
            assert words[6::2] == ["group", "fresh", "rank", "cumulative"]
            rank += int(words[11])
            assert rank == int(words[13])
            if h != 8 or (r, s) not in module["cut"]:
                continue
            threshold = module["cut"][r, s]
            label = words[7].split(".")[0].split("_")[0]
            if "to" in label:
                assert int(label.split("to")[0]) >= threshold
                continue
            for profile in label.split("|"):
                values = module["decode"](profile)
                assert len(values) == r + s
                if sum(values) < threshold:
                    mixed.add((r, s, values[:s], values[s:]))
        totals[h, r, s] = rank
    assert mixed == module["coupled"]
    for (r, s), middle in sorted(dimensions.items()):
        incoming = totals[7, r, s]
        outgoing = totals[8, r, s] + ranks[r, s]
        assert incoming + outgoing <= middle
        print(
            r, s, middle, incoming, outgoing, middle - incoming - outgoing, flush=True
        )

    return totals


def audit_joint(totals):
    rows = (here / "joint.log").read_text().splitlines(keepends=True)
    counts = Counter()
    rank = 0
    for line in rows:
        words = line.split()
        assert words[0:5] == ["h", "8", "r", "0", "s"]
        s = int(words[5])
        assert 0 <= s <= 2 and words[7].endswith(f".{s}")
        assert not any(k > s for k in counts)
        assert words[6::2] == ["group", "fresh", "rank", "cumulative"]
        counts[s] += int(words[11])
        rank += int(words[11])
        assert rank == int(words[13])
    gains = [counts[s] - totals[8, 0, s] for s in range(3)]
    assert gains == [0, 11, 1]
    incoming = sum(totals[7, 0, s] for s in range(4))
    assert incoming + rank + totals[8, 0, 3] == 239020
    print("Primary zero", incoming, rank, totals[8, 0, 3], "gains", gains, flush=True)
    return rows


def audit_extra(totals, ranks):
    extra = (here / "extra.log").read_text().splitlines(keepends=True)
    first, last = (s.split() for s in extra)
    assert first[:8] == ["h", "7", "r", "1", "s", "2", "group", "7to13.2"]
    assert int(first[11]) == int(first[13]) == 1086
    assert last[:6] == ["primary", "one,", "primary", "excess", ">=", "5"]
    assert last[6::2] == ["rows", "columns", "rank", "augmented"]
    rows, size, direct, augmented = map(int, last[7::2])
    middle = sum(
        int(u[-1])
        for u in (
            s.split() for s in (here.parent / "secondary").read_text().splitlines()
        )
        if u[:3] == ["1", "2", "8"] and int(u[5], 16) >= 5
    )
    assert (
        middle == size == 3146
        and rows == 2962
        and size - int(first[11]) == direct == 2060
    )
    assert augmented == direct + 1
    total = (
        totals[8, 1, 1]
        + augmented
        + ranks[1, 1]
        + totals[8, 1, 2]
        + ranks[1, 2]
        - direct
    )
    assert (
        total == 751408 and total + totals[7, 1, 1] + totals[7, 1, 2] == 550962 + 390522
    )
    print("Primary one", "coupled rank", total, "gain", augmented - direct, flush=True)
    return extra


def replay(check_only=False, block=None, joint_only=False):
    ranks = runpy.run_path(str(here / "multiplicities.py"))["audit"]()
    shape_table = {}
    for row in (here / "schur.log").read_text().splitlines(keepends=True):
        tag = tuple(map(int, row.split()[:2]))
        shape_table.setdefault(tag, []).append(row)
    assert set(shape_table) == set(ranks)
    print("Weighted scalar ranks", dict(sorted(ranks.items())), flush=True)
    transcript = (here / "verify.log").read_text().splitlines(keepends=True)
    blocks = {}
    for row in transcript:
        tag = tuple(int(x) for x in row.split()[1:6:2])
        blocks.setdefault(tag, []).append(row)
    totals = audit_transcript(blocks, ranks)
    joint = audit_joint(totals)
    extra = audit_extra(totals, ranks)
    if block and tuple(block) not in blocks:
        raise ValueError(f"Choose from {sorted(blocks)}")
    with TemporaryDirectory() as tmp:
        for name in ("check", "project"):
            subprocess.run([build(name, tmp)], cwd=here, env=env, check=True)
        schur = build("schur", tmp)
        exe = build("solve", tmp)
        for h in (7, 8):
            for r in range(3):
                for s in range(4):
                    tag = h, r, s
                    rows = blocks[tag]
                    layout = run(exe, h, r, s, layout=True)
                    if tag == (7, 2, 3):
                        assert layout == "".join(rows)
                    else:
                        assert layout.splitlines() == [
                            line.split()[7] for line in rows
                        ], tag
        labels = run(exe, 8, 0, 102, layout=True).splitlines()
        assert labels == [x.split()[7] for x in joint]
        if check_only:
            replay_shapes(schur, shape_table, 2, 2, ["55", "551", "65"])
            return
        if not block:
            result = run(exe, 8, 0, 102)
            print(result, end="", flush=True)
            if result != "".join(joint):
                raise RuntimeError("Joint primary-zero rank transcript differs")
            if joint_only:
                return
        for tag in [tuple(block)] if block else blocks:
            result = run(exe, *tag)
            print(result, end="", flush=True)
            target = blocks[tag] + (extra if tag == (8, 1, 1) else [])
            if result != "".join(target):
                raise RuntimeError(f"Rank transcript differs for {tag}")
            h, r, s = tag
            if h == 8 and (r, s) in shape_table:
                replay_shapes(schur, shape_table, r, s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--check", action="store_true", help="Run the small tests and validate supports"
    )
    options.add_argument("--block", type=int, nargs=3, metavar=("H", "R", "S"))
    options.add_argument(
        "--joint", action="store_true", help="Replay the coupled primary-zero test"
    )
    args = parser.parse_args()
    replay(args.check, args.block, args.joint)
