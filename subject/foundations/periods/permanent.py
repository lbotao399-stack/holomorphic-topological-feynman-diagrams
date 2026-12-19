"""Realize a 0-1 permanent through squarefree one-loop current words."""

from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "evaluator"))
from evaluate import Graph, evaluate  # noqa: E402
from htk.linalg import det  # noqa: E402


def lagrange(table, x):
    return sum(
        v * prod(F(x - j, i - j) for j in table if i != j) for i, v in table.items()
    )


def matrix_sources(A, k, u):
    d = len(A)
    h = d * k
    L = [[A[i][j % d] + u * int(i == j % d) for j in range(h)] for i in range(d)]
    L.extend([int(i == j) for j in range(h)] for i in range(d, h))
    edges = [(i, (i + 1) % (h + 1)) for i in range(h + 1)]
    y = [[0] * h] + [[-row[j] for row in L] for j in range(h)]
    lam = [[a - b for a, b in zip(y[i], y[i - 1], strict=True)] for i in range(h)]
    return Graph(h + 1, edges), lam, det(L)


def via_kernel(A):
    d = len(A)
    poles = {}
    widths = set()
    for u in range(d + 1, 2 * d + 2):
        moments = {}
        for k in range(1, d + 2):
            g, lam, determinant = matrix_sources(A, k, u)
            h = d * k
            factor = (-1) ** h * factorial(h + d) / determinant
            assert determinant and factor
            # Use a width implying a unique normalized integer. The
            # interpolation algorithm on a polygon actually returns width zero.
            width = F(1, 4 * factorial(h + d))
            widths.add(width)
            r = evaluate(
                g,
                h,
                0,
                lam,
                word=[(0, i) for i in range(d)],
                method="g-series",
                width=width,
            )
            lo, hi = sorted(v * factor for v in r.interval)
            assert hi - lo <= F(1, 4) and -((-lo) // 1) == hi // 1
            moments[k] = hi // 1
        poles[u] = (-1) ** d * lagrange(moments, -1)
    return lagrange(poles, 0), len(poles) ** 2, len(widths)


def check():
    for A in (
        [[1]],
        [[1, 1], [1, 1]],
        [[1, 0], [1, 0]],
        [[0, 1, 1], [1, 1, 0], [1, 0, 1]],
    ):
        d = len(A)
        ans, calls, widths = via_kernel(A)
        direct = sum(
            prod(A[i][j] for i, j in enumerate(p)) for p in permutations(range(d))
        )
        assert ans == direct and widths == d + 1
        print(
            "size",
            d,
            "calls",
            calls,
            "permanent",
            ans,
            "agrees with direct permutations",
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
