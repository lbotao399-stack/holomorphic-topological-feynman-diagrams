"""Two independent integrated pairs coupled by zero, one or two powers of distance squared."""

from collections import Counter
from functools import lru_cache
from flint import fmpq_mpoly_ctx
from blocks import check, pairs, perm
import terminal


def angular():
    """Homogeneous insertion coefficients, including both entries at infinity."""
    ring = fmpq_mpoly_ctx.get(("a", "b", "c", "x", "y", "z"))
    a, b, c, x, y, z = ring.gens()
    transverse = (a * c - (a + c - b) ** 2 / 4) * (x * z - (x + z - y) ** 2 / 4)
    mean = a * z + c * x - (a + c - b) * (x + z - y) / 2
    terms = [ring.constant(1), mean, mean * mean + 4 * transverse / 15]
    return tuple(
        tuple((tuple(map(int, k[:3])), tuple(map(int, k[3:])), v) for k, v in t.terms())
        for t in terms
    )


COEFFICIENTS = angular()


@lru_cache(300000)
def pair(a, b, h):
    """The remaining two points have positive link, or separate into two bubbles."""
    check(
        -2 <= h < 8
        and sum(a) == sum(b) == 16 - h
        and max(a + b) < 8
        and all(i + j + h < 16 for i, j in zip(a, b)),
        (a, b, h),
    )
    if h > 0:
        return terminal.sunset(a, b, h)
    return {
        0: sum(
            t * terminal.bubble(*shift(a, u)[:2]) * terminal.bubble(*shift(b, v)[:2])
            for u, v, t in COEFFICIENTS[-h]
        )
    }


def shift(b, n):
    return tuple(i - j for i, j in zip(b, n))


def links(z, v):
    """Two-point products before the common 1/Gamma(8) factor."""
    a, b, c, d, h = z
    if a[v]:
        a, b = b, a
    check(a[v] == 0 and b[v] in (0, -1, -2), z)
    rest = tuple(i for i in range(4) if i != v)
    aa = perm(a, rest)
    bb = perm(b, rest)
    cc = perm(c, rest)
    dd = tuple(d[pairs.index(tuple(sorted((j, v))))] for j in rest)
    out = Counter()
    for u, vv, t in COEFFICIENTS[-b[v]]:
        left = pair(aa, shift(bb, u), h)
        right = pair(cc, shift(dd, vv), c[v])
        for i, r in left.items():
            for j, s in right.items():
                out[tuple(sorted((i, j)))] += r * s * t
    return out
