"""Rebuild the degree-seven transport rank witnesses."""

import os
import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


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
        chars = run(
            [sys.executable, "-IB", str(here.parent / "dimensions.py")],
            env=env,
            cwd=tmp,
            capture_output=True,
            text=True,
            check=True,
        )
        n = sum(
            int(v)
            for d, h, x, v in map(str.split, chars.stdout.splitlines())
            if d == "7" and h == "8"
        )
        assert n == 36833
        out = ""
        ranks = {}
        for job in ((7, 6), (8, 6), (7, 5), (8, 5), (7, 4), (7, 3), ()):
            proc = run(
                [solver, *map(str, job)],
                env=env,
                cwd=here,
                check=False,
                capture_output=True,
                text=True,
            )
            if proc.returncode:
                print(proc.stderr, file=sys.stderr)
                proc.check_returncode()
            print(proc.stdout, end="", flush=True)
            out += proc.stdout
            for line in proc.stdout.splitlines():
                fields = line.split()
                ranks[int(fields[1]), fields[5]] = int(fields[-1])
        incoming = sum(ranks[7, r] for r in ("3", "4", "5", "6"))
        outgoing = sum(ranks[8, r] for r in ("3+4", "5", "6"))
        proof = f"degree 7 dimension {n} incoming {incoming} outgoing {outgoing} deficit {n - incoming - outgoing}\n"
        print(proof, end="")
        if out + proof != (here / "verify.log").read_text():
            raise RuntimeError("Rank transcript differs")


if __name__ == "__main__":
    main()
