"""Certify the linked chain equations by exact integer row reduction."""

import os
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


def inspect(matrix):
    assert len(matrix) == 126 and all(len(row) == 108 for row in matrix)
    pivots = {}
    remainders = set()
    for row in matrix:
        v = row.copy()
        for i in range(106):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = v
                break
            p = pivots[i]
            v = [p[i] * a - v[i] * b for a, b in zip(v, p)]
            divisor = gcd(*v)
            if divisor > 1:
                v = [x // divisor for x in v]
        else:
            a, b = v[-2:]
            if a or b:
                assert a and b
                remainders.add(Fraction(-b, a))
    print("generator rank", len(pivots))
    print("required first to second coefficient ratio", *sorted(remainders))
    assert len(pivots) == 80 and remainders == {42}
    # Free coordinates zero. Verify the recovered rational coefficients on
    # the original integer rows, independently of the echelon form.
    x = [Fraction(0) for _ in range(106)]
    for i, p in sorted(pivots.items(), reverse=True):
        x[i] = Fraction(42 * p[-2] + p[-1] - sum(a * b for a, b in zip(x, p)), p[i])
    denominator = lcm(*(v.denominator for v in x))
    nums = [int(v * denominator) for v in x]
    for row in matrix:
        assert sum(a * b for a, b in zip(nums, row)) == denominator * (
            42 * row[-2] + row[-1]
        )
    print("integer equations verified", len(matrix), "common denominator", denominator)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run([sys.executable, "-IB", "dimensions.py"], cwd=here, check=True)
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / "waves")
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-Wall",
                "-Wextra",
                "-O3",
                "-ftrapv",
                "waves.cpp",
                "-o",
                exe,
            ],
            cwd=here,
            check=True,
        )
        output = run([exe], cwd=here, capture_output=True, text=True, check=True)
        print(output.stderr, end="")
        inspect([list(map(int, line.split())) for line in output.stdout.splitlines()])


if __name__ == "__main__":
    main()
