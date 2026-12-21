"""Fix the twelve-gauge coefficient and measure both terms of the octic obstruction."""

import sys
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fourth import pair, power, roots, skew


def parity(w):
    return (-1) ** sum(i > j for i, j in combinations(w, 2))


def projection():
    # Alternate six columns in two rows. The fixed-flag positions reduce
    # to five-column polarization after the two end insertions.
    a = b = F(0)
    for k in range(7):
        terms = (-1) ** k * comb(6, k)
        a += F(terms * (-1) ** k, comb(6, k))
        if k < 6:
            b += F(terms * (6 - k) ** 2 * (-1) ** k, 36 * comb(5, k))
        if k:
            b -= F(terms * k**2 * (-1) ** (k - 1), 36 * comb(5, k - 1))
    assert a == b == 7
    # Independent labeled swaps, flag locations and five-column assignments.
    ans = F(0)
    distinct = 0
    for mask in range(64):
        for i in range(6):
            for j in range(6):
                # Flags inserted at i on row 0 and j on row 1.
                x = (mask >> i) & 1
                y = 1 ^ ((mask >> j) & 1)
                if x == y:
                    continue
                distinct += 1
                moved = mask.bit_count() - x
                ans += F((-1) ** (mask.bit_count() + x + moved), comb(5, moved))
    assert ans == 7 * 36
    print(
        "projector factor",
        a,
        "contracted factor",
        b,
        "distinct-row assignments",
        distinct,
        "labelled sum",
        ans,
    )


def derivative():
    # Independent Cartan evaluation, with doubled E8 coordinates as in fourth.py.
    r = roots()
    inner = r @ r.T // 4
    x = (r[:, 0], r[:, 1])
    y = (r[:, 2] + r[:, 4], r[:, 3] + r[:, 5])
    h = (r[:, 6] + r[:, 7], np.zeros(len(r), dtype=np.int64))
    w, v = skew(x, y), skew(x, h)
    assert 240**2 * 64 * 72**6 < 2**63
    # Entries have denominator 2^12. Include the second derivative of the sixth power.
    row = pair(power(w, 4), power(v, 2))
    norm = inner**2 + np.maximum(-inner, 0) @ np.maximum(inner, 0)

    def moment(t, div):
        return tuple(F(30 * int((t * a).sum()), 2**12 * div) for a in row)

    original = moment(norm, 4)
    wheel = moment(inner**2, 28)
    assert moment(1, 1) == (0, 0)
    assert original == (0, 432000) and wheel == (0, F(432000, 35))
    print("YY derivatives divided by i, F and G", original[1], wheel[1])
    return wheel[1] / original[1]


def wick(remaining):
    # Actual two endpoints of each edge in the order of their contractions.
    # Put B first and then the remaining open slots on the disk.
    ext = list(range(remaining + 1))
    path = list(range(len(ext), len(ext) + 5))
    start = len(path) + len(ext)
    outgoing = [start + 2 * i for i in range(6)]
    incoming = [start + 2 * ((i - 1) % 6) + 1 for i in range(6)]
    order = []
    for j in range(5):
        order.extend((path[j], incoming[j], outgoing[j]))
    order.extend((*ext, incoming[5], outgoing[5]))
    assert sorted(order) == list(range(start + 12))
    return parity(order)


def check():
    projection()
    ratio = derivative()
    assert ratio == F(1, 35)
    assert wick(8) == wick(10) == 1
    heat = -F(1, factorial(5))
    disk = F(comb(7, 2) * factorial(2), factorial(10))
    # After the cyclic variation the outgoing leg moves past nine odd letters.
    hit = 10 * 2 * parity([9, *range(9)])
    obstruction = hit * disk * heat * wick(8) / 2
    assert obstruction == F(1, 1036800)
    correction = -obstruction / 2
    print(
        "order two",
        "marked hit",
        hit,
        "wheel",
        obstruction,
        "G",
        correction,
        "F",
        ratio * correction,
    )
    # Two flags on the twelve-gauge correction. Move them to the right,
    # putting the incoming one first, then contract the skew path of length five.
    signs = []
    for i, j in permutations((10, 11)):
        seq = [i, *range(5), j, *range(5, 10)]
        signs.append(parity(seq) * parity([i, j]))
    assert signs == [-1, -1]
    prefactor = heat * wick(10) * correction * sum(signs) / 2
    assert prefactor == -F(1, 248832000)
    print("order three", "flag signs", *signs, "wheel factor", prefactor)
    marks = (-38900736000, 72576000)
    wheel = tuple(prefactor * x for x in marks)
    # Direct theta integration in primitive.py.
    theta = (F(35, 3), F(7, 24))
    result = tuple(x + y for x, y in zip(wheel, theta))
    assert result == (168, 0)
    print("inserted wheel", *wheel, "theta", *theta, "sum", *result)
    print("first probe divided by (1-i)", result[0] * 240)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
