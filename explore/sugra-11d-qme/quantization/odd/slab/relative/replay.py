"""Rebuild the determinant-four transport witnesses and Ward minors."""

import os
import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
jobs = [(4, d) for d in range(4, 8)] + [(5, d) for d in range(1, 10)]
jobs += [(6, 9), (6, 10), (6, 8), (7, 10), (7, 9), (7, 8), (8, 9), ()]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    with TemporaryDirectory() as tmp:

        def invoke(command):
            proc = run(
                command, check=False, capture_output=True, cwd=tmp, env=env, text=True
            )
            if proc.returncode:
                print(proc.stderr, file=sys.stderr)
                proc.check_returncode()
            return proc.stdout

        shape = invoke([sys.executable, "-IB", str(here / "dimensions.py")])
        (Path(tmp) / "shape.log").write_text(shape)
        solver = str(Path(tmp) / "solve")
        blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        invoke(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                "-Wall",
                "-Wextra",
                str(here / "solve.cpp"),
                *blas,
                "-o",
                solver,
            ]
        )
        out = invoke([sys.executable, "-IB", str(here / "minor.py")])
        print(out, end="", flush=True)
        for job in jobs:
            block = invoke([solver, *map(str, job)])
            print(block, end="", flush=True)
            out += block
        if out != (here / "verify.log").read_text():
            raise RuntimeError("Witness transcript differs")


if __name__ == "__main__":
    main()
