"""Joint horizontal test for the gradient and scalar integration."""

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
bracket = here.parent / "bracket"
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]


def run(tmp: Path, name: str) -> str:
    exe = tmp / name
    flags = ["-DSCALARJET"] if name == "m5" else []
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-Wall",
            "-Wextra",
            "-O3",
            "-I",
            str(bracket),
            *flags,
            str(here / "gradient.cpp"),
            *blas,
            "-o",
            str(exe),
        ],
        check=True,
        cwd=tmp,
        env=env,
    )
    result = subprocess.check_output(
        [str(exe), str(tmp / "rows")],
        cwd=bracket / name,
        text=True,
        env=env,
    )
    print(result, end="", flush=True)
    return result


if __name__ == "__main__":
    with TemporaryDirectory() as td:
        log = "".join(run(Path(td), name) for name in ("m4", "m5"))
    if log != (here / "gradient.log").read_text():
        raise RuntimeError("Different joint gradient ranks")
