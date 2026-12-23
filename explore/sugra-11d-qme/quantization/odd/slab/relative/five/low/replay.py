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


def replay(check_only=False, pair=None):
    with TemporaryDirectory() as tmp:
        for name in ("check", "project"):
            subprocess.run([build(name, tmp)], cwd=here, env=env, check=True)
        exe = build("solve", tmp)
        for h, r in pairs:
            subprocess.run(
                [exe, str(h), str(r), "--layout"], env=env, cwd=here, check=True
            )
        if check_only:
            return
        transcript = (here / "verify.log").read_text().splitlines(keepends=True)
        for h, r in [pair] if pair else pairs:
            prefix = f"h {h} r {r} "
            target = "".join(s for s in transcript if s.startswith(prefix))
            result = subprocess.run(
                [exe, str(h), str(r)],
                cwd=here,
                env=env,
                stdout=subprocess.PIPE,
                text=True,
                check=True,
            )
            print(result.stdout, end="", flush=True)
            if not target or result.stdout != target:
                raise RuntimeError(f"Rank transcript differs for h={h}, r={r}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--check", action="store_true", help="Run the small tests only"
    )
    options.add_argument("--pair", type=int, nargs=2, metavar=("H", "R"))
    args = parser.parse_args()
    if args.pair and tuple(args.pair) not in pairs:
        parser.error("Choose H in {7, 8} and R in {1, 2, 3}")
    replay(args.check, args.pair)
