"""Invariant frame test with one exterior fourth power. See kostant.md."""

import importlib.util
import os
import subprocess
import tempfile
from pathlib import Path

parent = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("frame", parent / "frame.py")
frame = importlib.util.module_from_spec(spec)
spec.loader.exec_module(frame)

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "pivot"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++17",
                "-O3",
                parent / "frame.cpp",
                "-o",
                binary,
            ],
            check=True,
        )
        src = [k for k in frame.space(2, 6, (4,), 0) if frame.hw(k) == 0]
        for prime in (1009, 997):
            rank = frame.solve(binary, prime, 7, src, [frame.up, frame.st, frame.diff])
            print(prime, len(src), rank)
            assert rank == len(src) == 1620
