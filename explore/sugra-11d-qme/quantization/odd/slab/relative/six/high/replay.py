"""Two consecutive rank witnesses in relative degree six, r >= 4."""

from pathlib import Path
import os
from subprocess import run
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]


def calculate():
    with TemporaryDirectory() as tmp:

        def build(source):
            exe = Path(tmp) / source
            run(
                [
                    os.environ.get("CXX", "c++"),
                    "-std=c++20",
                    "-O3",
                    "-Wall",
                    "-Wextra",
                    str(here / (source + ".cpp")),
                    *blas,
                    "-o",
                    exe,
                ],
                check=True,
            )
            return exe

        def rank(exe, *args):
            r = run(
                [exe, *map(str, args)],
                cwd=here.parent / "three",
                env=env,
                check=True,
                stdout=-1,
                text=True,
            )
            print(r.stdout, end="", flush=True)
            return int(r.stdout.split()[-1])

        crossed = build("crossed")
        i = rank(crossed, 7)
        o = rank(crossed, 8)
        assert i + o == 2410
        four = build("four")
        x = sum(
            rank(four, 7, *stage)
            for stage in [(4, 4, 90), (5, 5, 587), (6, 6, 1630), (7, 9, 4589)]
        )
        y = sum(
            rank(four, 8, *stage)
            for stage in [(4, 4, 2467), (5, 5, 8567), (6, 8, 22858)]
        )
        assert x + y == 40788
        print("incoming", x + i, "outgoing", y + o, "total", x + y + i + o)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    calculate()
