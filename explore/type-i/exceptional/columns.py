"""Pointwise E8 cohomology through two columns of height five."""

import json
import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from characters import denominator, parts, sign, trace

FORESTS = json.loads((HERE / "forests.json").read_text())
PRIME = 1009


@cache
def weight(i, j, k):
    """Sym^(i-k) g times Sym^(j-k) g times exterior^k g, projected to invariants."""
    if min(i, j) < k:
        return 0
    total = sum(
        F(
            sign(z) * trace(tuple(sorted(x + y + z))),
            denominator(x) * denominator(y) * denominator(z),
        )
        for x in parts(i - k)
        for y in parts(j - k)
        for z in parts(k)
    )
    assert total.denominator == 1
    return int(total)


def current(i, j, k):
    """Products of three even and two exterior generators at the given weight."""
    return sum(
        1
        for u, v in product(range(2), repeat=2)
        if u + v == k
        for t in range(min(i, j) + 1)
        if i - t - 2 * u - v >= 0
        and j - t - u - 2 * v >= 0
        and (i - t - 2 * u - v) % 2 == (j - t - u - 2 * v) % 2 == 0
    )


def highest(f, i, j, k):
    return f(i, j, k) - f(i + 1, j - 1, k)


def bracket(left, right):
    return (left @ right - right @ left) % PRIME


def determinant(i, j, k, rows):
    """Evaluate the images on a fixed list of integer skew matrices, modulo p."""
    count = len(rows)
    if not count:
        return 1
    assert 1 <= k <= j <= i <= 5
    gen = np.random.PCG64(21231)

    def skew():
        a = (gen.random_raw((12, 10, 10))[:count] % PRIME).astype(np.int64)
        return (a - a.transpose(0, 2, 1)) % PRIME

    values = [skew() for _ in range(k + 1)]
    values.append(bracket(values[0], values[1]))
    # Ten-by-ten products, a 100-term trace or two reduced scalar factors.
    assert 100 * PRIME**2 < 2**62

    @cache
    def chain(word):
        if len(word) == 1:
            return values[word[0]]
        return bracket(values[word[0]], chain(word[1:]))

    @cache
    def tree(word):
        return np.einsum("sij,sji->s", values[word[0]], chain(word[1:])) % PRIME

    def column(row):
        part, seq = [tuple(map(int, w)) for w in row.split("-")]
        assert min(part) >= 2 and sum(part) == i + j - k
        assert sorted(seq) == list(range(i + j - k))
        out = np.zeros(count, dtype=np.int64)
        for flips in product((0, 1), repeat=j - k):
            pairs = tuple(x for b in flips for x in (b, 1 - b))
            for z in permutations(range(2, k + 2)):
                args = (0,) * (i - j) + pairs + z
                t = (-1) ** (sum(flips) + sum(a > b for a, b in combinations(z, 2)))
                start = 0
                for size in part:
                    end = start + size
                    t = t * tree(tuple(args[l] for l in seq[start:end])) % PRIME
                    start = end
                out = (out + t) % PRIME
        return out

    value = int(sp.Matrix([column(r).tolist() for r in rows]).det()) % PRIME
    chain.cache_clear()
    tree.cache_clear()
    assert value, (i, j, k)
    return value


def main():
    used = set()
    print(
        "columns | dimensions by double jets | outgoing ranks k>=1 | nonzero minors mod",
        PRIME,
        "| cohomology",
    )
    for i in range(6):
        for j in range(i + 1):
            dims = [highest(weight, i, j, k) for k in range(j + 1)]
            classes = [highest(current, i, j, k) for k in range(j + 1)]
            ranks, cert = [0], []
            for k in range(1, j + 1):
                key = f"{i}{j}{k}"
                rows = FORESTS.get(key, [])
                ranks.append(len(rows))
                if rows:
                    used.add(key)
                    cert.append((k, determinant(i, j, k, rows)))
            ranks.append(0)
            assert all(
                dims[k] == classes[k] + ranks[k] + ranks[k + 1] for k in range(j + 1)
            )
            print((i, j), dims, ranks[1:-1], cert, classes)
    assert used == set(FORESTS)
    print(len(used), "minors", sum(map(len, FORESTS.values())), "columns")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
