"""Conservative support for scalar and one-vector transport at determinant order eight."""

from functools import lru_cache

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic import horizontal_strips, tests, trace_allowed
from straighten import corners, partitions, shear, transpose


def contains(s, t):
    return len(s) >= len(t) and all(i >= j for i, j in zip(s, t))


@lru_cache(None)
def strips(s, k):
    return tuple(horizontal_strips(s, k))


@lru_cache(None)
def content(s):
    return sum(j - i for i, n in enumerate(s) for j in range(n))


@lru_cache(None)
def cubic(d, s):
    if not trace_allowed(d, s):
        return True
    if not s or d < 2:
        return False
    if d % 2 == 0 and transpose(s).count(d // 2) >= 4:
        return True
    if d == 5:
        return contains(s, (5, 5))
    if d == 6:
        return contains(s, (5, 4, 3)) or contains(s, (5, 5, 2))
    if d == 7:
        return contains(s, (5, 5, 3, 1)) or contains(s, (5, 5, 5))
    if d == 8:
        return contains(s, (7, 6, 6))
    if d == 9:
        return contains(s, (5, 5, 5, 5))
    if d == 10:
        return contains(s, (6, 6, 6, 6))
    return False


def doubled(d, s):
    return d == 6 and contains(s, (5, 5, 4))


@lru_cache(None)
def quartic(d, s):
    if cubic(d, s):
        return True
    if not s or d < 2:
        return False
    if trace_allowed(d - 1, s) and not doubled(d - 1, s):
        return False
    return all(cubic(d - 1, t) for k in (1, 2) for t in strips(s, k))


@lru_cache(None)
def scalar_excluded(d, s):
    if quartic(d, s):
        return True
    if not s or d < 2:
        return False
    if (not trace_allowed(d - 1, s) or doubled(d - 1, s)) and all(
        scalar_excluded(d - 1, t) for k in (1, 2) for t in strips(s, k)
    ):
        return True
    return all(
        not trace_allowed(d - 2, u) or (j >= 4 and scalar_excluded(d - 2, u))
        for j in range(6)
        for k in range(j + 1)
        for t in strips(s, k)
        for u in strips(t, j - k)
    )


@lru_cache(None)
def scalar(c):
    return shear(c, 8) and not any(scalar_excluded(*x) for x in tests(c, 8))


def subshapes(s, limit=100):
    if not s:
        yield ()
        return
    yield ()
    for i in range(1, min(s[0], limit) + 1):
        for tail in subshapes(s[1:], i):
            yield (i,) + tail


def casimir(s, d):
    return 2 * content(s) + (d - 1) * sum(s)


def quadratic_problem(d, s, t):
    return (
        len(t) <= d
        and d + content(s) - content(t) - 1 <= 0
        and any(
            (sum(t) - sum(x)) % 2 == 0
            and trace_allowed(d, x)
            and casimir(s, d) == casimir(x, d)
            for x in subshapes(t)
        )
    )


def exchange(s, terms, k):
    return all(
        content(s) - 2 * content(t) + content(u) < (-1 if k == 3 else -4)
        for t in terms
        for u in strips(t, k)
    )


@lru_cache(None)
def possible(d, s):
    if d == 8 and s == (6, 6, 6, 5):
        return False  # skew8.md, including vertical degree and positivity
    if not s:
        return True
    if d < 1:
        return False
    if trace_allowed(d, s) or any(quadratic_problem(d, s, t) for t in strips(s, 2)):
        return True
    for k in range(3, s[0] + 1):
        terms = [
            t
            for t in strips(s, k)
            if trace_allowed(d, t)
            and not (k >= 4 and cubic(d, t))
            and not (k >= 5 and quartic(d, t))
        ]
        if not terms:
            continue
        if k >= 5 or not exchange(s, terms, k):
            return True
        if not all((cubic if k == 3 else quartic)(d, t) for t in terms):
            return True
    return any(
        not scalar_excluded(d - 1, t) for k in range(s[0] + 1) for t in strips(s, k)
    )


def one(c):
    for r in corners(c):
        if scalar(r):
            continue
        a = (transpose(r) + (0,) * 4)[:4]
        if a[0] > 8:
            return False
        d = sum(r) - sum(a) - 1
        s = tuple(8 - i for i in a[::-1] if i < 8)
        if not possible(d, s):
            return False
    return True


if __name__ == "__main__":
    for f in (scalar, one):
        for q in range(18, 22):
            left = [c for c in partitions(q) if f(c)]
            print(f.__name__, q, len(left))
            print(*left)
