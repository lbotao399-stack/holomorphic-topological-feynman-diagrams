"""Build and compare all saved rank witnesses."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
import sys

here = Path(__file__).resolve().parent


def compare(name, command):
    actual = run(command, cwd=here, check=True, capture_output=True)
    if actual.stdout != (here / (name + ".log")).read_bytes():
        raise RuntimeError(name)


compare("dimensions", [sys.executable, "-IB", "dimensions.py"])
with TemporaryDirectory() as build:
    for name in ("pure", "comparison"):
        program = str(Path(build) / name)
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                "-Wall",
                "-Wextra",
                name + ".cpp",
                "-o",
                program,
            ],
            cwd=here,
            check=True,
        )
        compare(name, [program])
