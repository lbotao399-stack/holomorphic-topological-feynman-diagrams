"""Branching checks for the excess-seven diagonal action on Lie words."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial, prod
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parents[1] / "kernel")]
import characters as c  # noqa: E402
from width import test  # noqa: E402


def z(p):
    return prod(i**m * factorial(m) for i, m in Counter(p).items())


@cache
def nonsingletons(r, p):
    """Power sum coefficient of h_r[L-V]."""
    if r < 0 or sum(p) < 2 * r:
        return 0
    return sum(
        Fraction((-1) ** len(y) * c.pbw(x)[r - sum(y)], z(y))
        for x, y in c.split(p)
        if sum(y) <= r
    )


@cache
def row(r, s, p):
    """Coefficient of h_r with s singletons."""
    if s < 0 or s > r:
        return 0
    return sum(
        Fraction(nonsingletons(r - s, x), z(y)) for x, y in c.split(p) if sum(y) == s
    )


@cache
def product(a, b, cut, p):
    return sum(
        row(a, i, x) * row(b, j, y)
        for x, y in c.split(p)
        for i in range(min(a, cut) + 1)
        for j in range(min(b, cut - i) + 1)
    )


@cache
def source(a, b, cut):
    def character(p):
        return product(a, b, cut, p) - product(a + 1, b - 1, cut, p)

    out = c.char(character, a + b + 6)
    if cut == a + b:
        assert out == c.char(lambda p: c.schur_lie((a, b), p), a + b + 6)
    return out


def corners(k):
    for i, t in enumerate(k):
        if i + 1 == len(k) or t > k[i + 1]:
            yield k[:i] + ((t - 1,) if t > 1 else ()) + k[i + 1 :]


def digits(k):
    return "".join(format(x, "x") for x in k)


proven = set()
for line in (here / "columns.txt").read_text().splitlines():
    m, h, t, a, b, n, k, r, *columns = line.split()
    m, h, t, a, b, n, r = map(int, (m, h, t, a, b, n, r))
    k = tuple(int(x, 16) for x in k)
    assert n == a + b + 7 - m == sum(k)
    assert m in (0, 1) and t in (0, 1) and len(columns) == r > 0
    assert (m, a, b, h, k) not in proven
    src = source(a, b, h)
    if m:
        assert src[k] == r
    else:
        assert h == a + b and r == sum(src[u] for u in corners(k))
    proven.add((m, a, b, h, k))

cases = {
    (3, 2, 5): ["441111"],
    (3, 2, 1): [],
    (4, 1, 1): ["3111111111", "321111111", "32211111"],
    (4, 1, 0): [],
    (5, 1, 1): ["22111111111"],
}
for (a, b, h), expected in cases.items():
    src = source(a, b, h)
    left = []
    for part in c.parts(a + b + 7):
        k = part[::-1]
        if (0, a, b, a + b, k) in proven:
            continue
        if all(
            src[u]
            and (1, a, b, h, u) not in proven
            and (1, a, b, a + b, u) not in proven
            for u in corners(k)
        ):
            left.append(digits(k))
    assert sorted(left) == sorted(expected), (a, b, h, left)
    print((a, b), "max singletons", h, "possible", sorted(left))

width_two = c.char(lambda p: nonsingletons(4, p[1:]) if p[0] == 1 else 0, 11)
d = sum(m for k, m in width_two.items() if k[0] <= 2)
assert test() == (d, d) == (14, 14)
print("four nonsingletons, width at most two:", d)
