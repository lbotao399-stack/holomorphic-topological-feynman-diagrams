"""Lower ordinary degrees for the product of the two puncture primitives."""

import os
import subprocess
import sys
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
six = run_path(str(here / "frame-insertion.py"))
folder = six["FOLDER"]

if not __debug__:
    raise RuntimeError("Assertions are required.")
with TemporaryDirectory() as tmp:
    binary = Path(tmp) / "six"
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-ftrapv",
            str(folder / "six.cpp"),
            "-o",
            str(binary),
        ],
        check=True,
    )
    sys.argv = [str(folder / "six.py"), str(binary)]
    six["test"](15)
print("k T h d puncture plane degrees")
for k, h in ((9, 16), (9, 21), (10, 21), (11, 21)):
    T = 2 * k - 3
    d = T + 12 - h
    assert T >= 15 and (d <= 10 or (d == 11 and T == 15))
    degrees = [d - 1 + T - a for a in (0, 7, 9, 16)]
    assert degrees[0] > T + 2
    print(k, T, h, d, *degrees)
