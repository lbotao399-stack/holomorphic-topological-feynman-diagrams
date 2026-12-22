"""Polarize the row polynomials by extracting a square-free coefficient."""

import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path

p = 1009
assert __debug__


@cache
def square_free(n):
    # [x_1 ... x_n] (x_1 + ... + x_n)^n by multiplying linear forms.
    # Symmetry makes the coefficient common to every subset of the same size.
    layer = [1] + [0] * n
    for _ in range(n):
        layer = [0] + [sum(layer[k - 1] for _ in range(k)) for k in range(1, n + 1)]
    return layer[n]


def coefficient(blocks):
    return prod(square_free(n) for block in blocks for n in block)


def residue(v):
    return (v.numerator * pow(v.denominator, -1, p)) % p


def add(table, name, blocks, value):
    table[name, tuple(blocks)] += residue(value)


def digits(i):
    return tuple(int(t, 36) for t in i)


def expected(path):
    t = Counter()
    for file in ("high", "fourteen", "mixed"):
        for line in (path / (file + ".txt")).read_text().splitlines():
            name, lengths, *blocks, c = line.split()
            if file == "mixed" and lengths == "4444":
                continue
            for u in permutations(tuple(map(digits, blocks))):
                if file != "fourteen" and tuple(map(sum, u)) != digits(lengths):
                    continue
                # The determinant polynomials in octics.hpp use the trace factor
                # 2 on each of the three axes, common to both tested signatures.
                add(t, name, u, int(c) * coefficient(u) * (8 if file == "mixed" else 1))

    # Newton recursion in the power sums. One factor of 1/2 converts a trace.
    e = [Counter({(): Fraction(1)})]
    for k in range(1, 9):
        poly = Counter()
        for j in range(1, k + 1):
            for m, v in e[k - j].items():
                poly[tuple(sorted(m + (j,), reverse=True))] += (
                    (-1) ** (j - 1) * v / (2 * k)
                )
        e.append(poly)
    raw = Counter()
    for m, c in e[8].items():
        if min(m) >= 2:
            raw[tuple((i, i, 0) for i in m)] += 20160**2 * c
    for (a, m), (b, n) in product([(-180, (8,)), (Fraction(105, 2), (4, 4))], repeat=2):
        raw[tuple((i, 0, 0) for i in m) + tuple((0, i, 0) for i in n)] += a * b
    for blocks, c in raw.items():
        for u in permutations(blocks):
            if list(map(sum, u)) == sorted(map(sum, u), reverse=True):
                add(t, "88", u, Fraction(c * coefficient(u), square_free(8) ** 2))
    return t


def check():
    assert Fraction(2 * square_free(2) ** 2, square_free(4)) == Fraction(1, 3)
    reference = expected(Path(sys.argv[1]))
    data = Counter()
    for line in sys.stdin:
        name, c, *groups = line.split()
        blocks = [tuple(map(int, z.split(","))) for z in groups]
        add(data, name, blocks, int(c))
    counts = Counter()
    for key in sorted(set(reference) | set(data)):
        assert (reference[key] - data[key]) % p == 0, (key, reference[key], data[key])
        if reference[key] % p:
            counts[key[0]] += 1
    assert len(counts) == 9
    for name, n in sorted(counts.items()):
        print(name, n)
    print("Total nonzero labelled coefficients", sum(counts.values()))


if __name__ == "__main__":
    check()
