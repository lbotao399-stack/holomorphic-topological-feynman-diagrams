"""Exceptional trace Jacobian and equivariant transgression checks."""

import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from current5 import P, minor
from descent import cyclic
from fourth import roots


def colours():
    doubled = roots()
    x = np.array([2**j for j in range(8)], dtype=np.int64)
    # Roots in fourth.py are doubled to avoid half-integral coordinates.
    z = doubled @ x
    cols = []
    degrees = (2, 8, 12, 14, 18, 20, 24, 30)
    for m in degrees:
        factor = m * pow(2, -m, P) % P
        powers = np.array([pow(int(x), m - 1, P) for x in z], dtype=np.int64)
        cols.append(factor * (powers @ doubled) % P)
    value = minor(cols)
    assert value == 261
    print("adjoint traces", *degrees, "Jacobian mod", P, value)
    print("m, level, gauge arity, bare A, primitive degree, tensor coefficient")
    for m in degrees[2:]:
        bare = 2 * m - 11
        coeff = Fraction(comb(m - 1, 5) * factorial(m - 6), factorial(2 * m - 6))
        assert coeff == Fraction(factorial(m - 1), factorial(5) * factorial(2 * m - 6))
        print(m, m - 6, 2 * m - 6, bare, 2 * m - 1, coeff)


def equivariant(k):
    """x=-A, z=D x even, h=φ even, D z = hx − xh, curvature h + tz + t²xx."""
    difference = Counter()

    def add(t, word, coefficient):
        v, sign = cyclic(word)
        if sign:
            difference[t, v] += sign * coefficient

    for blocks in product(("h", "z", "xx"), repeat=k):
        w = "".join(blocks)
        t = len(w) - w.count("h")
        if t:
            add(t - 1, w, -t)
    for blocks in product(("h", "z", "xx"), repeat=k - 1):
        w = "x" + "".join(blocks)
        t = len(w) - 1 - w.count("h")
        sign = 1
        for i, letter in enumerate(w):
            a, b = w[:i], w[i + 1 :]
            if letter == "x":
                add(t, a + "z" + b, k * sign)
                sign *= -1
            elif letter == "z":
                add(t, a + "hx" + b, k * sign)
                add(t, a + "xh" + b, -k * sign)
    assert not any(difference.values())
    cyclic.cache_clear()
    return len(difference)


def coefficients(m):
    level = m - 6
    for h in range(level + 1):
        r = level - h
        integral = sum(
            Fraction((-1) ** i * comb(level, i), 6 + r + i) for i in range(level + 1)
        )
        from_words = (
            Fraction((-1) ** r * comb(m - 1, 5) * comb(level, h), factorial(m - 1))
            * integral
        )
        from_beta = Fraction(
            (-1) ** h * factorial(5 + r) * factorial(level),
            factorial(5) * factorial(h) * factorial(r) * factorial(6 + 2 * r + h),
        )
        assert from_words == from_beta
        if not h:
            assert from_beta == Fraction(
                factorial(m - 1), factorial(5) * factorial(2 * m - 6)
            )
        assert 1 + 5 + 2 * r + 2 * h - (2 * m - 11) == 5
    return level + 1


def differences():
    degrees = (2, 8, 12, 14, 18, 20, 24, 30)
    for n in degrees:
        for k in range(n + 1):
            value = sum((-1) ** (n - d) * comb(n, d) * d**k for d in range(n + 1))
            assert value == (factorial(n) if k == n else 0)
    print("finite differences in fundamental degrees", *degrees)


def simultaneous():
    rows = (12, 14, 18, 20, 24, 30)
    subsets = [v for k in range(1, 7) for v in combinations(rows, k)]
    assert len(subsets) == 63
    for n in range(2, 6):
        gaps = [2 * n + 4 + sum(2 * m - 11 for m in v) - 5 * n for v in subsets]
        assert min(gaps) == 17 - 3 * n > 0
        print(
            "order",
            n,
            "subsets",
            len(subsets),
            "minimum length minus weight",
            min(gaps),
        )
    assert 2 * 3 + 4 + (2 * 8 - 11) == 5 * 3
    print("octic order three length minus weight", 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    colours()
    for k in range(2, 9):
        print("degree", k, "cyclic coefficients", equivariant(k))
    for m in (8, 12, 14, 18, 20, 24, 30):
        print("degree", m, "top form coefficients", coefficients(m))
    simultaneous()
    differences()
