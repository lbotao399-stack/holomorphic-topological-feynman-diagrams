"""Replay the single-coordinate and two-coordinate shear descents."""

from functools import lru_cache
from itertools import product

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from straighten import corners, partitions, shear, transpose


def horizontal_strips(sigma, size):
    for cuts in product(*(range(i - j + 1) for i, j in zip(sigma, sigma[1:] + (0,)))):
        if sum(cuts) == size:
            yield tuple(i - j for i, j in zip(sigma, cuts) if i > j)


def trace_allowed(dim, sigma):
    return sum(min(2, i) for i in sigma) <= dim


@lru_cache(None)
def excluded(dim, sigma):
    if not trace_allowed(dim, sigma):
        return True
    if not sigma or dim < 5:
        return False
    if dim % 2 == 0 and transpose(sigma).count(dim // 2) >= 4:
        return True
    if dim == 5:
        return sigma == (6, 6, 1)
    if trace_allowed(dim - 1, sigma) and not (
        dim == 7 and sigma in ((6, 6, 6), (6, 6, 5))
    ):
        return False
    return all(
        excluded(dim - 1, tau) for k in (1, 2) for tau in horizontal_strips(sigma, k)
    )


def tests(colour, n):
    for nu in corners(transpose(colour)):
        a = (nu + (0,) * 4)[:4]
        yield sum(nu) - sum(a) - 1, tuple(n - i for i in a[::-1] if i < n)


if __name__ == "__main__":
    for n, q in ((6, 18), (7, 18), (7, 19)):
        initial = [c for c in partitions(q) if shear(c, n)]
        left = [c for c in initial if not any(excluded(*x) for x in tests(c, n))]
        print(
            "n =",
            n,
            "q =",
            q,
            "quadratic candidates",
            len(initial),
            "after cubic tests",
            len(left),
        )
        print(*left)
