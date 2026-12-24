"""One-process verification of the last plane layer."""

import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

here = Path(__file__).resolve().parent


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder) / "solve"
        data = Path(folder) / "chains"
        for args in [("checks.py",), ("cycles.py", str(data))]:
            subprocess.run([sys.executable, "-IB", *args], cwd=here, check=True)
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O3",
                str(here / "solve.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with data.open() as fh:
            subprocess.run([str(exe)], stdin=fh, check=True)


if __name__ == "__main__":
    run()
