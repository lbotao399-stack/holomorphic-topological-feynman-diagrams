"""The two remaining binary colours at eighteen gauge letters."""

import os
import sys
from fractions import Fraction
from math import prod
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path[:0] = [str(wall / "support"), str(wall / "h1")]
import verify19 as previous  # noqa: E402
from cartan import P, R, col, insert, kinds, pair, power, test  # noqa: E402

base = previous.base
families = [
    [(0, 0)],
    [(8, 0)],
    [(12, 0)],
    [(14, 0)],
    [(6, 6)],
    [(10, 4)],
    [(16 - j, j) for j in range(0, 9, 2)],
]


def commuting(j, family):
    count = 0
    for a, b in family:
        remaining = 18 - a - b
        for d in range(0, remaining // 2 + 1, 2):
            count += 0 <= j - b - d <= min(a - b, remaining - 2 * d)
    return count


def gradient(sample, j):
    # Same Cartan evaluation rows as h1/cartan.py, with no third argument.
    values = np.array(
        [
            [pow(103 + 29 * sample + z * 17 + k, 17, P) for z in range(8)]
            for k in range(2)
        ]
    )
    a, b = (values @ R.T) % P
    det = (np.outer(a, b) - np.outer(b, a)) % P
    weights = np.outer(power(a, 7 - j), power(a, 11 - j)) % P
    return int((power(det, j) * pair * weights).sum()) % P


def main():
    samples = [test(i) for i in range(14)]
    old = base.schur(previous.model, 18)
    target = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), 18)
    for j in range(10):
        shape = (18 - j, j) if j else (18,)
        assert old.get(shape, 0) + int(j in (5, 6)) == target.get(shape, 0)
    blocks = {5: {}, 6: {}}
    remaining = {
        (j, k): commuting(j, family)
        for j in blocks
        for k, family in enumerate(families)
        if commuting(j, family)
    }
    for line in (here / "columns.txt").read_text().splitlines():
        name, sector, number, *columns = line.split()
        shape = tuple(int(x, 36) for x in name)
        j = shape[1]
        assert shape == (18 - j, j)
        k = int(sector)
        assert len(columns) == int(number) == remaining.pop((j, k))
        for record in columns:
            perm = [int(x, 36) for x in record]
            assert sorted(perm) == list(range(18))
            c = col(shape, perm, kinds[k])
            arr = np.array(
                [
                    sum(z * prod(get(h) for h in item) for item, z in c.items()) % P
                    for get in samples
                ]
            )
            assert insert(blocks[j], arr)
    assert not remaining
    for j, piv in blocks.items():
        shape = (18 - j, j)
        assert old[shape] + 1 == target[shape]
        assert insert(piv, np.array([gradient(i, j) for i in range(len(samples))]))
        print(
            shape,
            "Cartan",
            len(piv) - 1,
            "+ 1 =",
            len(piv),
            "all",
            old[shape],
            "+ 1 =",
            target[shape],
        )


if __name__ == "__main__":
    main()
