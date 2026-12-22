"""Conservative colour support for two-vector transport at determinant order eight."""

from functools import lru_cache
from itertools import combinations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic import trace_allowed
from shear8 import (
    casimir,
    cubic,
    exchange,
    one,
    possible,
    quadratic_problem,
    quartic,
    scalar_excluded,
    strips,
    subshapes,
)
from straighten import corners, partitions, transpose


def weights(nu, p):
    """Levi weights in H_p(Hom(U,W), S_nu(U+W)), dim U=4."""
    padded = nu + (0,) * 7
    for ids in combinations(range(4 + p), 4):
        if sum(ids) != 6 + p:
            continue
        a = tuple(padded[i] - i + j for j, i in enumerate(ids))
        b = tuple(
            padded[k] - k + j + 4
            for j, k in enumerate(i for i in range(len(padded)) if i not in ids)
            if padded[k] - k + j + 4
        )
        yield a, b


@lru_cache(None)
def radical(s, r):
    if not r:
        return {s}
    return {
        u
        for t in radical(s, r - 1)
        for j in range((t[0] if t else 0) + 1)
        for u in strips(t, j)
    }


def quadratic_two(d, s):
    return any(
        len(t) <= d
        and any(
            (sum(t) - sum(x)) % 2 == 0
            and trace_allowed(d, x)
            and casimir(s, d) == casimir(x, d)
            for x in subshapes(t)
        )
        for a in strips(s, 3)
        for t in strips(a, 1)
    )


def q_one(d, s):
    return any(quadratic_problem(d, s, t) for t in strips(s, 2))


def residual(d, s, k):
    return [t for t in strips(s, k) if trace_allowed(d, t)]


@lru_cache(None)
def one_over_field(d, s, generic):
    if not s or trace_allowed(d, s) or q_one(d, s):
        return True
    for k in range(3, s[0] + 1):
        terms = [
            t
            for t in residual(d, s, k)
            if not (generic and k >= 4 and cubic(d, t))
            and not (generic and k >= 5 and quartic(d, t))
        ]
        if not terms:
            continue
        if not generic or k >= 5 or not exchange(s, terms, k):
            return True
        if not all((cubic if k == 3 else quartic)(d, t) for t in terms):
            return True
    return False


def two_harmonic(d, s):
    for k in range(3, s[0] + 1):
        for second_order in range(k, s[0] + 1):
            for a in strips(s, second_order):
                for t in residual(d, a, k):
                    if k >= 4 and cubic(d, t):
                        continue
                    if k >= 5 and quartic(d, t):
                        continue
                    return True
    return False


@lru_cache(None)
def two_point(d, s):
    if d < 0:
        return False
    if not s or not d:
        return True
    if not any(
        len(t) <= d
        for k in range(2, s[0] + 1)
        for second_order in range(k, s[0] + 1)
        for a in strips(s, second_order)
        for t in strips(a, k)
    ):
        return False
    if any(
        trace_allowed(d - r, t) for r in range(min(2, d) + 1) for t in radical(s, r)
    ):
        return True
    if one_over_field(d, s, False) or any(
        one_over_field(d - 1, t, True) for t in radical(s, 1)
    ):
        return True
    if quadratic_two(d, s) or any(
        q_one(d, t) for k in range(3, s[0] + 1) for t in strips(s, k)
    ):
        return True
    return two_harmonic(d, s)


def point(scalars):
    for p in range(3):
        for a, b in weights(transpose(scalars), p):
            d = sum(b) - 1
            s = tuple(8 - i for i in a[::-1] if i < 8)
            if a[0] > 8 or d < 0:
                ok = False
            elif p == 0:
                ok = two_point(d, s)
            elif p == 1:
                ok = possible(d, s)
            else:
                ok = not scalar_excluded(d, s)
            yield p, a, b, d, s, ok


@lru_cache(None)
def excluded(r):
    return not one(r) and not any(t[-1] for t in point(r))


def two(c):
    return not any(excluded(r) for r in corners(c))


if __name__ == "__main__":
    for c, r in [
        ((5, 5, 5, 4), (5, 5, 4, 4)),
        ((8, 5, 3, 3), (7, 5, 3, 3)),
        ((9, 6, 4), (8, 6, 4)),
        ((10, 6, 3), (9, 6, 3)),
        ((12, 6, 1), (11, 6, 1)),
    ]:
        print("colour", c, "corner", r, "excluded", excluded(r))
        for t in point(r):
            print(*t)
    left = [c for c in partitions(19) if two(c)]
    print("two", 19, len(left))
    print(*left)
