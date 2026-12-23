"""Rebuild and audit the relative-momentum rank bounds."""

import os
import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
jobs = [
    # Minimum strict slots left after taking linear-field cohomology.
    (3, 0, 0),
    (3, 1, 0),
    (2, 2, 0),
    (1, 3, 0),
    (0, 4, 0),
    # Main incoming ranks.
    (3, 3, 0),
    (2, 4, 0),
    (1, 5, 0),
    (0, 6, 0),
    # Outgoing ranks and the coupled gravity test.
    (3, 4, 0),
    (2, 5, 0),
    (2, 5, 0, 3),
    (1, 6, 0),
    (0, 7, 0),
]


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
        for r in range(4):
            result = run(
                [sys.executable, "-IB", str(here / "dimensions.py"), str(r)],
                env=env,
                cwd=tmp,
                capture_output=True,
                check=True,
            )
            (Path(tmp) / f"b{r}").write_bytes(result.stdout)
        solver = str(Path(tmp) / "solve")
        blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        run(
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
            ],
            env=env,
            cwd=tmp,
            check=True,
        )
        lines = (here / "verify.log").read_text().splitlines()
        assert len(lines) == len(jobs)
        for job, expected in zip(jobs, lines):
            proc = run(
                [solver, *map(str, job)],
                check=False,
                env=env,
                cwd=tmp,
                text=True,
                capture_output=True,
            )
            if proc.returncode:
                print(proc.stderr, file=sys.stderr)
                proc.check_returncode()
            output = proc.stdout.strip()
            print(output, flush=True)
            if output != expected:
                raise RuntimeError(f"Expected {expected}")


if __name__ == "__main__":
    main()
