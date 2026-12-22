import os
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, factorial
from pathlib import Path

ref = Path(
    os.environ.get(
        "WALL_EXC", Path(__file__).resolve().parent / "../../../../type-i/exceptional"
    )
)
sys.path.insert(0, str(ref))
from fifth import (
    action,
    cyclic,
    denominator,
    generators,
    metric,
    parts,
    pbw,
    power_sum,
    split,
    trace,
)
from fifth import schur as two


@cache
def sym_octics(p):
    if sum(p) < 16:
        return F(0)
    return (
        sum(cyclic(8, a) * cyclic(8, b) for a, b in split(p))
        + (cyclic(8, tuple(i // 2 for i in p)) if all(i % 2 == 0 for i in p) else 0)
    ) / 2


@cache
def symlie(ks, p):
    if min(ks) < 0 or sum(ks) > sum(p):
        return F(0)
    if len(ks) == 1:
        return pbw(p)[ks[0]]
    return sum(pbw(x)[ks[0]] * symlie(ks[1:], y) for x, y in split(p) if pbw(x)[ks[0]])


@cache
def schur_lie(shape, p):
    if sum(p) < sum(shape):
        return F(0)
    n = len(shape)
    return sum(
        (-1) ** sum(i > j for a, i in enumerate(s) for j in s[a + 1 :])
        * symlie(
            tuple(sorted((shape[i] + s[i] - i for i in range(n)), reverse=True)), p
        )
        for s in permutations(range(n))
    )


@cache
def extra(shape, p):
    u = schur_lie(shape, p)
    if p and p[0] == 1:
        u -= schur_lie(shape, p[1:])
    return u


def schur(ch, n):
    a = Counter()
    for p in parts(n):
        c = ch(p)
        if c:
            for shape, m in power_sum(p).items():
                a[shape] += c * m
    assert all(F(v).denominator == 1 for v in a.values())
    return {k: int(v) for k, v in a.items() if v}


def src(p):
    return sum(
        metric(x) * (generators(y) + sym_octics(y) + extra((5, 5, 5), y))
        for x, y in split(p)
    )


def diff(p):
    return F(trace(p), denominator(p)) - src(p)


here = Path(__file__).resolve().parent


def label(k):
    return "".join(format(i, "x") for i in k)


def dims():
    triple = schur(lambda p: extra((5, 5, 5), p), 16)
    assert triple == {(6, 6, 4): 1, (6, 5, 4, 1): 1, (5, 5, 4, 1, 1): 1}
    left = schur(diff, 16)
    assert left == {(8, 4, 4): 1}
    tall = (1,) * 16
    print("E8", trace(tall), "model", src(tall) * denominator(tall), "remainder", left)
    print("555 first bracket", triple)
    for s, t, fn, mode in ((6, 6, "rows16.txt", True), (10, 4, "pair16.txt", False)):
        d = schur(lambda p, s=s, t=t: two(s, t, p) - action(s, t, p), 16)
        actual = {label(k): v for k, v in d.items()}
        for row in (here / fn).read_text().splitlines():
            name, *rest = row.split()
            if mode:
                k, *rest = rest
                assert k in ("2", "3")
            m, *cols = rest
            assert len(cols) == int(m) == actual.pop(name)
        assert not actual
        print(s, t, "shapes", len(d), "rank", sum(d.values()))
    expect = {}
    for a, b in ((4, 1), (3, 2), (6, 1), (5, 2), (4, 3)):
        d = schur(
            lambda p, a=a, b=b: schur_lie((a, b), p[1:]) if p and p[0] == 1 else 0, 10
        )
        for k, m in d.items():
            expect[a, b, label(k)] = (m, m - int(k == (1,) * 10 and (a, b) == (4, 1)))
        print(
            "action",
            a,
            b,
            "shapes",
            len(d),
            "rank",
            sum(d.values()) - int((a, b) == (4, 1)),
        )
    for row in (here / "action.txt").read_text().splitlines():
        a, b, s, m, r, *cols = row.split()
        assert expect.pop((int(a), int(b), s)) == (int(m), int(r))
        assert len(cols) == int(r)
    assert not expect


def ff(x, k):
    return factorial(x) // factorial(x - k) if 0 <= k <= x else 0


def coef(q, r, j, k, weight):
    return sum(
        (-1) ** ell
        * comb(k, ell)
        * ff(q - j, k - ell)
        * ff(j, ell)
        * ff(r + j - weight, ell)
        * ff(weight - j, k - ell)
        for ell in range(k + 1)
    )


def calc():
    coeff62 = comb(8, 2) + 128 * factorial(8) // (2880 * 8 * 4)
    assert coeff62 == 84
    a = 8 * (-180) * 2 * coeff62
    b = -(20160**2) // (2 * 4 * 3 * 4)
    val = a * (coef(8, 6, 1, 4, 7) + coef(8, 6, 7, 4, 7)) + b * coef(8, 6, 4, 4, 7)
    assert val == -219469824000
    print("10,4 projection onto 8+6", val)
    z = []
    for k in range(0, 9, 2):
        x = 180**2 * coef(8, 8, 0, k, 8) + 20160**2 // 128 * coef(8, 8, 4, k, 8)
        z.append(x)
    assert z == [3207600, -609638400, 256048128000, 0, 126414618624000]
    y = 20160**2 // 60 * coef(10, 6, 5, 6, 8)
    assert y == -17557585920000
    print("two octics, 8+8", z, "10+6 at k=6", y)


if __name__ == "__main__":
    dims()
    calc()
