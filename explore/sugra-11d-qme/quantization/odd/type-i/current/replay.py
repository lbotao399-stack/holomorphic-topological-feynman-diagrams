"""Exact tested ranks for Lie transport on the marked current quotient."""

import os
import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from dimensions import dimensions


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    dims = dimensions()
    rows = (here / "verify.log").read_text().splitlines()
    ranks = {}
    with TemporaryDirectory() as tmp:
        solver = str(Path(tmp) / "hook")
        blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                "-Wall",
                "-Wextra",
                "-ffp-contract=off",
                str(here / "hook.cpp"),
                *blas,
                "-o",
                solver,
            ],
            cwd=tmp,
            env=env,
            check=True,
        )
        for line in rows:
            h, r, source, tests, rank = map(int, line.split()[1::2])
            assert dims[r, h] == source and (r, h) not in ranks
            result = run(
                [solver, str(h), str(r), str(source), str(tests)],
                cwd=tmp,
                env=env,
                text=True,
                stdout=-1,
                check=True,
            )
            if result.stdout != line + "\n":
                raise RuntimeError(result.stdout)
            ranks[r, h] = rank
            print(line, flush=True)
    # Linear-field degrees through seven are 0,3,5,7.
    for r in (4, 3, 2, 1):
        for degree in (0, 3, 5, 7):
            h = 7 - r - degree
            if h >= 0:
                assert ranks.get((r, h - 1), 0) + ranks.get((r, h), 0) == dims[r, h]


if __name__ == "__main__":
    main()
