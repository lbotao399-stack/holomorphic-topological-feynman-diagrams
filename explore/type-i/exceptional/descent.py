"""Ordered top-disk symbols, Weil transgression and the two-factor primitive."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from descendant_disk import operation


@cache
def cyclic(word):
    # Total grading: x = -A odd, z = D x even.
    orbit = {}
    for j in range(len(word)):
        u, v = word[:j], word[j:]
        sign = (-1) ** (u.count("x") * v.count("x"))
        if orbit.setdefault(v + u, sign) != sign:
            return "", 0
    w = min(orbit)
    return w, orbit[w]


def accumulate(terms, w, coefficient):
    v, sign = cyclic(w)
    if sign:
        terms[v] += sign * coefficient


def weil(k):
    # F_t=t z+t^2 x^2. Check D c_U(t) against the derivative of U(F_t)
    # in the free algebra modulo signed rotations, before any identities of E8.
    difference = Counter()
    for blocks in product(("z", "xx"), repeat=k):
        w = "".join(blocks)
        accumulate(difference, w, -len(w))
    for blocks in product(("z", "xx"), repeat=k - 1):
        w = "x" + "".join(blocks)
        sign = 1
        for j, letter in enumerate(w):
            if letter == "x":
                accumulate(difference, w[:j] + "z" + w[j + 1 :], sign * k)
                sign *= -1
    assert all(v == 0 for v in difference.values())
    return len(difference)


def triangle(m):
    # For t^p, t^q in U,V the c-terms have exponents p-1, q-1.
    # The ordered square gives the product coefficient by direct integration.
    total = 0
    for r in range(2, m - 5, 2):
        s = m - r
        for p, q in product(range(r, 2 * r + 1), range(s, 2 * s + 1)):
            integral = F(1, p * (p + q))
            assert p * integral == F(1, p + q)
            assert -q * integral == F(1, p + q) - F(1, p)
            total += 1
    return total


def words(level):
    # Expand F_t=t F-t(1-t) A^2. Select the five F's.
    m = 6 + level
    disk = {w: a / (m + level) for w, a in operation(5, level).items() if -1 not in w}
    integ = sum(F((-1) ** j * comb(level, j), m + j) for j in range(level + 1))
    cs = {}
    for positions in combinations(range(m - 1), 5):
        slots = []
        i = 0
        for j in range(m - 1):
            if j in positions:
                slots.append(i)
                i += 1
            else:
                i += 2
        assert i == 5 + 2 * level
        cs[tuple(slots)] = -m * (-1) ** (level + comb(5, 2)) * integ / factorial(m)
    assert cs == {w: -v for w, v in disk.items()}
    return len(cs), next(iter(disk.values()))


def moments(n):
    # The sign is positive on the real rotation-root coordinate, as in measure.py.
    return F(28) + F(128, 2**n)


def mixed(m):
    # Subtract the two unmixed parts of the tensor-product trace.
    a = moments(2)
    b = moments(4)
    assert a == 60 and b == 36
    value = 0
    for j in range(2, m, 2):
        value += comb(m, j) * moments(j) * moments(m - j)
        if max(j, m - j) < 6:
            assert m == 8 and j == 4 and b == F(1, 100) * a**2
    assert value > 0
    return value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for k in range(2, 13):
        print("power", k, "cyclic differential checks", weil(k))
    for level in range(0, 11, 2):
        m = 6 + level
        count, unit = words(level)
        print("level", level, "top words", count, "unit", unit)
        if level:
            print("mixed moment", mixed(m), "two-parameter identities", triangle(m))
