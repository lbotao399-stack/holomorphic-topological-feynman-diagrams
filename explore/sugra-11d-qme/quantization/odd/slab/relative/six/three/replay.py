"""Rebuild and check the degree-six bracket rank witnesses."""

import os
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


def replay(folder, jobs):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    with TemporaryDirectory() as tmp:
        solver = str(Path(tmp) / "solve")
        blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                "-Wall",
                "-Wextra",
                str(folder / "solve.cpp"),
                *blas,
                "-o",
                solver,
            ],
            env=env,
            cwd=tmp,
            check=True,
        )
        if folder == here:
            check = str(Path(tmp) / "check")
            run(
                [
                    os.environ.get("CXX", "c++"),
                    "-std=c++20",
                    "-O3",
                    str(here / "check.cpp"),
                    *blas,
                    "-o",
                    check,
                ],
                env=env,
                cwd=tmp,
                check=True,
            )
            run([check], env=env, cwd=tmp, check=True)
        out = ""
        for job in jobs:
            proc = run(
                [solver, str(job)], env=env, cwd=here, capture_output=True, text=True
            )
            if proc.returncode:
                print(proc.stderr, file=sys.stderr)
                proc.check_returncode()
            print(proc.stdout, end="", flush=True)
            out += proc.stdout
        if out != (folder / "verify.log").read_text():
            raise RuntimeError("Rank transcript differs")


if __name__ == "__main__":
    replay(here, (7, 8))
