"""Replay the degree-four ranks by terminal pairings."""

import argparse
import os
import subprocess
import sys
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


def replay(check_only=False, block=None):
    trial = subprocess.run(
        [sys.executable, "-IB", "trial.py"],
        cwd=here,
        env=env,
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    if trial.stdout != (here / "dims").read_text():
        raise RuntimeError("Trial sizes differ")
    transcript = (here / "verify.log").read_text().splitlines(keepends=True)
    blocks = {}
    for row in transcript:
        tag = tuple(int(x) for x in row.split()[1:6:2])
        blocks.setdefault(tag, []).append(row)
    if block and tuple(block) not in blocks:
        raise ValueError(f"Choose from {sorted(blocks)}")
    with TemporaryDirectory() as tmp:
        for name in ("project",):
            subprocess.run([build(name, tmp)], cwd=here, env=env, check=True)
        exe = build("solve", tmp)
        assert set(blocks) == {
            (h, r, s) for h in (7, 8) for r, s in [(3, 1), (3, 2), (4, 2)]
        }
        for tag in blocks:
            run(exe, *tag, layout=True)
        if check_only:
            if run(exe, 7, 4, 2) != "".join(blocks[7, 4, 2]):
                raise RuntimeError("Small rank differs")
            return
        for tag in [tuple(block)] if block else blocks:
            result = run(exe, *tag)
            print(result, end="", flush=True)
            if result != "".join(blocks[tag]):
                raise RuntimeError(f"Rank transcript differs for {tag}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--check", action="store_true", help="Run the small tests and validate supports"
    )
    options.add_argument("--block", type=int, nargs=3, metavar=("H", "R", "S"))
    args = parser.parse_args()
    replay(args.check, args.block)
