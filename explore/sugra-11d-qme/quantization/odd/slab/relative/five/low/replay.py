"""Check the three distinguished-vector blocks at relative degree five."""

import argparse
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
pairs = [(h, r) for h in (7, 8) for r in (1, 2, 3)]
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


def replay(check_only=False, pair=None, joint=False):
    with TemporaryDirectory() as tmp:
        for name in ("check", "project", "crossed"):
            subprocess.run(
                [build(name, tmp)], cwd=here, env=env, stdout=sys.stderr, check=True
            )
        exe = build("solve", tmp)
        for h, r in pairs:
            subprocess.run(
                [exe, str(h), str(r), "--layout"], env=env, cwd=here, check=True
            )
        transcript = (here / "verify.log").read_text().splitlines(keepends=True)
        mixed = (here / "joint.log").read_text().splitlines(keepends=True)
        diagonal = [s.split() for s in transcript if s.startswith("h 8 r 2 ")]
        rank = 0
        assert 0 < len(mixed) <= len(diagonal)
        for a, b in zip(mixed, diagonal):
            words = a.split()
            assert words[:6] == b[:6]
            rank += int(words[9])
            assert rank == int(words[11])
        assert mixed[-1].split()[5] == "13_1111122"
        assert rank == 80468
        totals = {}
        for line in (here.parent / "high/d5").read_text().splitlines():
            d, r, h, _x, z, size = line.split()
            if (d, r) == ("5", "2") and int(z[-1]) >= 3:
                totals[int(h)] = totals.get(int(h), 0) + int(size)
        assert totals[8] == 121496
        assert totals[8] - 41033 == int(diagonal[len(mixed) - 1][11]) == rank - 5
        assert (
            sum(
                int(s.split()[9])
                for s in transcript
                if s.startswith("h 7 r 2 group ")
                and s.split()[5] in ("6to8", "14", "23", "13")
            )
            == 41033
        )
        totals = {(h, r): 0 for h, r in pairs}
        for line in transcript:
            words = line.split()
            if words[4] == "group":
                key = int(words[1]), int(words[3])
                totals[key] += int(words[9])
                assert totals[key] == int(words[11])
        assert [totals[p] for p in pairs] == [
            60342,
            92622,
            37597,
            129196,
            306521,
            184862,
        ]
        assert (
            189543 + 399143
            == sum(totals[h, r] for h in (7, 8) for r in (1, 2)) + rank - 80463
        )
        if check_only:
            return
        if joint:
            pair = (8, 1)
        for h, r in [pair] if pair else pairs:
            prefix = f"h {h} r {r} "
            target = "".join(s for s in transcript if s.startswith(prefix))
            if (h, r) == (8, 1):
                target += "".join(mixed)
            result = subprocess.run(
                [exe, str(h), str(r)],
                cwd=here,
                env=env,
                stdout=subprocess.PIPE,
                text=True,
                check=True,
            )
            if not target or result.stdout != target:
                raise RuntimeError(f"Rank transcript differs for h={h}, r={r}")
            if pair:
                print(result.stdout, end="", flush=True)
            else:
                print(
                    "".join(
                        s
                        for s in result.stdout.splitlines(keepends=True)
                        if s.startswith(prefix)
                    ),
                    end="",
                    flush=True,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--check", action="store_true", help="Run the small tests only"
    )
    options.add_argument("--pair", type=int, nargs=2, metavar=("H", "R"))
    options.add_argument(
        "--joint", action="store_true", help="Replay the coupled outgoing test"
    )
    args = parser.parse_args()
    if args.pair and tuple(args.pair) not in pairs:
        parser.error("Choose H in {7, 8} and R in {1, 2, 3}")
    replay(args.check, args.pair, args.joint)
