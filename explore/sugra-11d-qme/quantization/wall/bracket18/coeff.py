"""A second nonzero cyclic projection of the mixed tetrahedron."""

import os
import sys
from itertools import product
from math import comb
from pathlib import Path

import numpy as np

Q = Path(os.environ.get("WALL_ROOT", Path(__file__).resolve().parent.parent)).resolve()
sys.path.insert(0, str(Q / "old18"))
from first import P, R, T, det, mul, power


def calc(t):
    x, y, z = t
    E = np.zeros((3, 8), dtype=np.int64)
    for i, (lo, h) in enumerate([(0, x), (x, x + y), (x + y, x + y + z)]):
        E[i, lo:h] = 1
    out = 0
    for _ in range(1 if sum(t) < 8 else 2):
        E[2, 7] *= -1
        X, Y, Z = [v[T] for v in (E @ R.T) % P]
        D = det(X, Y, Z)
        a, b, c = X.T
        d, e, f = Y.T
        u = (
            mul(d, d, b, c)
            + 2 * mul(a, d, b, f)
            + 2 * mul(a, d, e, c)
            + mul(a, a, e, f)
        ) % P
        out += int(mul(power(D, 4), u).sum())
    return out * (1 if sum(t) < 8 else pow(2, -1, P)) % P


def test():
    tot = 0
    for t in product(range(1, 4), range(1, 4), range(1, 3)):
        v = calc(t)
        w = 1
        for i, j in zip((3, 3, 2), t):
            w = w * comb(i, j) * pow(j, -1, P) * (-1) ** (j - 1) % P
        tot = (tot + v * w) % P
    assert tot == 755
    print("tetrahedron 664 Cartan coefficient", tot)


if __name__ == "__main__":
    test()
