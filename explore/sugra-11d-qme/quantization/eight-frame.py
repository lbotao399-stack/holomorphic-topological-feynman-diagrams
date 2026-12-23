"""Weight 26 of the relative planar chains needed in frame degrees 14 and 16."""

import os
import runpy
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PLANAR = HERE.parent / "further-twist" / "coherence" / "translations"


def check(rows):
    dim = runpy.run_path(str(PLANAR / "verify.py"))["dimensions"](26, 2)
    ranks = {}
    for line in rows:
        fields = line.split()
        assert fields[:5] == ["cap", "2", "weight", "26", "degree"]
        n = int(fields[5])
        assert fields[6:10] == ["dimensions", str(dim[n]), str(dim[n - 1]), "rank"]
        assert fields[11:13] == ["mod", "251"]
        assert n not in ranks
        ranks[n] = int(fields[10])
    assert sorted(ranks) == [5, 6, 7, 8, 12, 13]
    for n in (5, 7, 12):
        assert ranks[n] + ranks[n + 1] == dim[n]
        print("degree", n, "dimension", dim[n], "out", ranks[n], "in", ranks[n + 1])
    for h in (14, 16):
        assert 25 - h <= 11
        degrees = [24 - h + 13 - a for a in (0, 7, 9, 16)]
        assert all(n >= 13 or n in (5, 7, 12) for n in degrees)
        print("frame", h, "ordinary", 25 - h, "preceding puncture planar", degrees)
    assert 21 == 14 + 7 == 16 + 5
    print("frame 21 factors through 14 and 16")


def generate():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "frame"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                str(PLANAR / "ranks.cpp"),
                "-o",
                str(binary),
            ],
            check=True,
        )
        for n in (5, 6, 7, 8, 12, 13):
            yield subprocess.check_output([str(binary), "26", str(n), "251"], text=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    check(generate())
