import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
q = here.parents[1]
p = q / "wall/paths"
sys.path.insert(0, str(p))
import frame


def test():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with TemporaryDirectory() as build:
        exe = Path(build) / "pivot"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++17",
                "-O3",
                str(p / "frame.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for q, N, L in [(21, 9, (1,)), (21, 9, (2,)), (21, 10, (3,)), (22, 9, ())]:
            rows = sorted(
                set().union(*(frame.paths(ell, q - ell, N, L) for ell in range(17, 20)))
            )
            print("shape", q, N, L)
            for item in rows:
                assert item[-1] == 0
                frame.run(exe, 1009, item)


if __name__ == "__main__":
    test()
