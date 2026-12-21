"""Tree calibration and simplex integral without straightening the wave symbols."""

import sys
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial
from pathlib import Path
from random import Random

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").is_file())
sys.path.insert(0, str(ROOT / "explore/type-i"))
from hexagon import det, gaussian_wedge, parity


def total(vectors):
    return tuple(map(sum, zip(*vectors)))


def minus(q):
    return tuple(-x for x in q)


def calibrated(left, right):
    """Retain every choice of undifferentiated slot and order at both disks."""
    q = minus(total(left))
    assert q == total(right)
    raw = 0
    sign = (-1) ** len(right)
    expected = sign * det((*left, *right[:-1]))
    for a, b in product(
        permutations(range(len(left))), permutations(range(len(right)))
    ):
        row = (q, *(left[i] for i in a[1:]), *(right[j] for j in b[1:]))
        term = parity(a) * parity(b) * det(row)
        assert term == expected
        raw += term
    return F(raw, factorial(len(left)) * factorial(len(right)))


def simplex(p, a, t):
    """Solve the six Kirchhoff equations and retain both internal momenta."""
    source = (total(p[:a]), *p[a : a + 4], total(p[a + 4 :]))
    partial = [total(source[:i]) for i in range(1, 7)]
    mean = tuple(F(sum(w * v for w, v in zip(t, col)), sum(t)) for col in zip(*partial))
    y = [total((u, minus(mean))) for u in partial]
    assert not any(sum(w * v for w, v in zip(t, col)) for col in zip(*y))
    left = (*p[:a], minus(y[0]))
    right = (*p[a + 4 :], y[4])
    assert minus(total(left)) == y[5] == total(right)
    return calibrated(left, right)


def check():
    rng = Random(56251)

    def momenta(n):
        rows = [tuple(rng.randrange(-4, 5) for _ in range(5)) for _ in range(n - 1)]
        return [*rows, minus(total(rows))]

    for r in range(1, 6):
        p = momenta(6)
        # Heat on a tree pulls the five barred differences to minus the volume.
        assert -calibrated(p[:r], p[r:]) == (-1) ** (r - 1) * det(p[:5])
    print("tree 1+5, 2+4, 3+3, 4+2, 5+1 coefficients 1 -1 1 -1 1")
    for a in (1, 2, 3):
        nonzero = 0
        for _ in range(7):
            p = momenta(8)
            t = [rng.randrange(1, 12) for _ in range(6)]
            src = (total(p[:a]), *p[a : a + 4], total(p[a + 4 :]))
            wedge = gaussian_wedge(t, src)
            assert wedge == [-F(x, sum(t)) * det(src[:5]) for x in t]
            corners = [simplex(p, a, [int(i == j) for j in range(6)]) for i in range(6)]
            assert simplex(p, a, t) == sum(v * w for v, w in zip(corners, t)) / sum(t)
            volume = F(1, factorial(5))
            flags = [*range(a), 8]
            for k in range(4):
                flags.extend((a + k, 9 + 2 * k, 10 + 2 * k))
            flags.extend((*range(a + 4, 8), 17))
            measured = volume * parity(flags) * sum(wedge) * sum(corners) / 6
            predicted = sum(
                F(4 - k, 720)
                * det((q, *p[a : a + 4]))
                * det((*p[:a], p[a + k], *p[a + 4 :]))
                for q in p[:a]
                for k in range(4)
            )
            assert measured == predicted
            nonzero += bool(measured)
        assert nonzero
        print("disk sizes", a + 1, 5 - a, "seven integral checks, nonzero", nonzero)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
