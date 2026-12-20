"""Independent incoming test on all transverse scalar primitives."""

import subprocess
import sys
from collections import Counter
from itertools import permutations
from math import factorial, prod

from cycles import MARK, ORDINARY, WEIGHTS, polarization


def powers(j):
    for x in range(j + 1):
        for y in range(j + 1 - x):
            yield x, y, j - x - y


def dimensions():
    exterior = Counter({(0, 0, 0, 0): 1})
    for order in range(2, 6):
        weights = Counter()
        for p in powers(order):
            for i in range(3):
                weights[tuple(z - (i == k) for k, z in enumerate(p))] += 1
        weights.subtract(powers(order - 1))
        assert min(weights.values()) >= 0
        for i, j, _ in weights.elements():
            exterior.update(
                {
                    (n + 1, h + order, x + i, y + j): count
                    for (n, h, x, y), count in exterior.items()
                    if n < 5 and h + order + 2 * (4 - n) <= 13
                }
            )
    result = []
    for r in range(1, 5):
        dim = 0
        for x, y, _ in powers(r):
            for a, b, c in permutations(range(3)):
                sign = (-1) ** ((a > b) + (a > c) + (b > c))
                dim += sign * exterior[5, 14 - r, 3 - a - x, 4 - b - y]
        result.append(dim)
    assert result == [75, 51, 21, 3]
    print("Marked transverse GL3 dimensions", result, flush=True)


def interpolation():
    # Extract only terms with degree >=2 for every fused vector.
    for mark in (False, True):
        for h in range(7):
            row = []
            for t in range(7):
                coef = [1]
                for x in range(7):
                    if x != t:
                        coef = [a - x * b for a, b in zip([0] + coef, coef + [0])]
                den = prod(t - x for x in range(7) if x != t)
                row.append(factorial(6) * sum(coef[2 : h + int(mark)]) // den)
            for k in range(7):
                assert sum(v * t**k for t, v in enumerate(row)) == factorial(6) * (
                    2 <= k < h + int(mark)
                )
            yield row


def run(exe):
    data = list(interpolation()) + list(ORDINARY) + [MARK]
    for mask, w in enumerate(WEIGHTS):
        if w:
            data.extend([(w,), *polarization(mask)])
    payload = " ".join(str(v) for row in data for v in row)
    subprocess.run([exe], input=payload, text=True, check=True)


if __name__ == "__main__":
    dimensions()
    run(sys.argv[1])
