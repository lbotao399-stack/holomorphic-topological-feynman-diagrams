"""Two consecutive rank witnesses in relative degree five, r >= 4."""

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
                cwd=here,
                env=env,
                check=True,
                stdout=-1,
                text=True,
            )
            print(r.stdout, end="", flush=True)
            return int(r.stdout.split()[-1])

        five = build("five")
        i = rank(five, 7)
        o = rank(five, 8)
        assert (i, o) == (3, 168)
        four = build("four")
        x = rank(four, 7)
        y = rank(four, 8)
        assert (x, y) == (4747, 34766)
        print("incoming", x + i, "outgoing", y + o, "total", x + y + i + o)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    calculate()
