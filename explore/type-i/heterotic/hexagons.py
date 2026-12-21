"""Six labelled insertions. Compare the lattice massless term with the actual heat evaluator."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "gravity"))
from waves import P, calculate

from moments import charges


@cache
def roots(f, exceptional):
    values = [
        (F(z, 2), count) for (n, z), count in charges(f, exceptional).items() if n == 1
    ]
    assert sum(v for z, v in values) == 480
    return (496,) + tuple(sum(count * z**k for z, count in values) for k in (2, 4, 6))


def constant(term, gauge):
    """Degree six of A-hat times (ch_ad + ch_real - 2), with gauge factorials."""
    R2 = term @ term
    p, u, v = [int(m.trace()) for m in (R2, R2 @ R2, R2 @ R2 @ R2)]
    ahat = (
        1,
        -F(p, 24),
        F(u, 2880) + F(p**2, 1152),
        -F(v, 181440) - F(p * u, 69120) - F(p**3, 82944),
    )
    tangent = (8, 2 * p, 2 * u, 2 * v)
    return sum(
        ahat[3 - j] * F(gauge[j] + tangent[j], factorial(2 * j)) for j in range(4)
    )


def polarized(waves, k, gauge):
    # Six finite differences kill all homogeneous terms missing a label.
    # Repeated gauge direction, distinct transverse rank-one Jacobians.
    value = F(0)
    for r in range(k + 1):
        for subset in combinations(range(k), r):
            R = sum((waves[i] for i in subset), np.zeros((5, 5), dtype=np.int64))
            assert not R.trace() and abs(R).max() <= 10
            for j in range(7 - k):
                inputs = tuple(v * j ** (2 * i) for i, v in enumerate(gauge))
                value += (-1) ** (6 - r - j) * comb(6 - k, j) * constant(R, inputs)
    return value / 2


def verify(v, f):
    waves = [np.outer(vi, pi) for vi, pi in zip(v, P)]
    for k in (0, 2, 4, 6):
        opened, closed = calculate(v, k) if k else (F(1), F(0))
        for label in ("E8xE8", "D16+"):
            gauge = roots(f, label == "E8xE8")
            wheel = opened * gauge[(6 - k) // 2] / 2
            massless = polarized(waves, k, gauge)
            assert wheel + closed == massless
            print(
                label,
                "vectors",
                k,
                "open",
                wheel,
                "closed",
                closed,
                "lattice",
                massless,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    v = np.array(
        [
            [0, 1, -1, -1, 1],
            [-1, 0, 1, -1, 0],
            [1, 2, 0, 1, -1],
            [0, 1, 1, 0, 1],
            [1, 0, 1, -1, 0],
            [1, -1, 1, -1, 0],
        ]
    )
    verify(v, (1, *([0] * 7)) * 2)
    # No reciprocal pairs. In this test the constrained loop cancels the
    # entire contribution of 496 gauge generators.
    test = np.zeros((6, 6), dtype=np.int64)
    for i in range(6):
        test[i, (i + 1) % 6] = 1
        test[i, (i + 2) % 6] = -1
    verify(test[:, :5], (2, 0, 1, -1, 1, 0, 0, 0, -1, 1, 0, 0, 1, 1, 0, 1))
