"""Compare the reconstructed jets against independent SU(2) color and translation formulas."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from pathlib import Path
import json, sys

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore/twisted-holography-N4/annular-handle"
    ),
)
from reconstruct import W


def multi(v):
    return factorial(sum(v)) // prod(factorial(i) for i in v)


def norm_coeff(v, *removed):
    """Coefficient of the remaining monomial in a power of a.a."""
    counts = [k - removed.count(i) for i, k in enumerate(v)]
    if min(counts) < 0 or any(t % 2 for t in counts):
        return 0
    return multi([t // 2 for t in counts])


@cache
def polarized(colors, i, j):
    """Matrix a cross (-), to the power len(colors), polarized."""
    counts = tuple(colors.count(r) for r in range(3))
    n = len(colors) - 1
    if n % 2:
        value = norm_coeff(counts, i, j) - int(i == j) * norm_coeff(counts)
    else:
        value = 0
        if i != j:
            r = 3 - i - j
            value = norm_coeff(counts, r) * (
                1 if (i, j) in [(0, 1), (1, 2), (2, 0)] else -1
            )
    return Q((-1) ** (n // 2) * value, multi(counts))


def undifferentiated(colors, X, Y):
    n = len(colors) - 1
    a, b = X[1:]
    if min(a, b) < 0 or a + b != n or Y[1:] != (b, a):
        return 0
    return Q((-1) ** (n + b), comb(n, b)) * polarized(colors, X[0], Y[0])


def outputs(n, u, v):
    for a, b in product(range(n + u + 1), range(n + v + 1)):
        c, d = n + u - a, n + v - b
        if min(a + b, c + d) < n:
            continue
        for i, j in product(range(3), repeat=2):
            yield (i, a, b), (j, c, d)


def verify(n):
    totals = [0, 0]
    active = [0, 0]
    for colors in combinations_with_replacement(range(3), n + 1):
        plain = tuple((i, 0, 0) for i in colors)
        for x, y in outputs(n, 0, 0):
            v = undifferentiated(colors, x, y)
            assert v == W(plain, x, y), (colors, x, y, v, W(plain, x, y))
            totals[0] += 1
            active[0] += int(v != 0)
        if n > 5:
            continue
        for r, s in [(1, 0), (0, 1)]:
            axis = 1 if r else 2

            def lower(h):
                return h[0], h[1] - r, h[2] - s

            slots = [
                plain[:k] + ((a, r, s),) + plain[k + 1 :] for k, a in enumerate(colors)
            ]
            for x, y in outputs(n, r, s):
                v = x[axis] * undifferentiated(colors, lower(x), y) + y[
                    axis
                ] * undifferentiated(colors, x, lower(y))
                actual = sum(W(t, x, y) for t in slots)
                assert v == actual, (colors, x, y, v, actual)
                totals[1] += 1
                active[1] += int(v != 0)
    return dict(
        order=n,
        undifferentiated=totals[0],
        undifferentiated_nonzero=active[0],
        translated=totals[1],
        translated_nonzero=active[1],
    )


if __name__ == "__main__":
    print(json.dumps([verify(n) for n in range(1, 7)], indent=2, sort_keys=True))
