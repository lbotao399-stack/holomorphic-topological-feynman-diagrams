"""Check the abelian attachment and endpoint laws using divided Bernstein monomials."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from functools import cache
from pathlib import Path
from math import factorial, comb, prod
import json

base = Path(__file__).resolve().parents[2] / "explore/physics/3d-induced-level"
sample = json.loads((base / "mixing.json").read_text())


@cache
def rise(b, k):
    # Argument b represents twice the initial value.
    return F(prod(range(b, b + 2 * k, 2)), 2**k)


def ordered(word):
    n = len(word)
    m = 0
    table = {(0, 0): [1]}
    for d in word:
        for _ in range(d):
            new = defaultdict(lambda: [0] * (m + 3))
            for (k, j), vec in table.items():
                left = new[k, j]
                right = new[k + 2, j]
                cross = new[k + 1, j + 1]
                for l, v in enumerate(vec):
                    left[l + 2] += (l + 1) * (l + 2) * v
                    right[l] += (m - l + 1) * (m - l + 2) * v
                    cross[l + 1] += 2 * (l + 1) * (m - l + 1) * v
            m += 2
            table = new
        for vec in table.values():
            vec.insert(0, 0)
            for l in range(m + 1):
                vec[l + 1] += vec[l]
        m += 1
    assert m == n + 2 * sum(word)
    c = [F(0)] * (m - n + 1)
    for (k, j), vec in table.items():
        h = (j + 1) // 2
        c[k] += vec[m] * rise(1, h) / rise(n, h)
    assert all(x > 0 for x in c)
    assert all((x * rise(n, (sum(word) + 1) // 2)).denominator == 1 for x in c)
    return [x * factorial(n) / factorial(m) for x in c]


def permuted(word):
    # Expand at Y rather than 1-Y. The integral of (4 t(1-t))^k
    # is 4^k (k!)^2 / (2k+1)!.
    n = len(word)
    row = [1]
    for d in word:
        new = [F(0)] * (len(row) + d)
        for k in range(d + 1):
            term = F(comb(d, k) * (-4) ** k * factorial(k) ** 2, factorial(2 * k + 1))
            for j, value in enumerate(row):
                new[j + k] += term * value
        row = new
    return sum(x * rise(n - 1, k) / rise(2 * n, k) for k, x in enumerate(row))


def norm(word):
    return prod(rise(3, d) for d in word) / rise(2 * len(word) + 1, sum(word))


def moments():
    rows = []
    for n, top in [(2, 8), (4, 6), (6, 4), (8, 3), (10, 2)]:
        groups = defaultdict(list)
        for d in range(top + 1):
            for slots in combinations_with_replacement(range(n), d):
                word = tuple(slots.count(i) for i in range(n))
                c = ordered(word)
                groups[tuple(sorted(word))].append(sum(c))
                assert marked(word, c, 0) == sum(c) * norm(word)
                for a in range(1, 9):
                    assert 0 < marked(word, c, a) < marked(word, c, a - 1)
                if word == (2, 0, 1, 3):
                    assert list(map(str, c)) == sample["bridge_2013"]
        for word, vals in groups.items():
            assert sum(vals) == len(vals) * permuted(word)
        rows.append([n, len(groups), sum(map(len, groups.values()))])
    for expected in sample["samples"]:
        word = tuple(int(k) for k, v in expected["jets"].items() for _ in range(v))
        n = len(word)
        mean = norm(word) * permuted(word)
        assert str(mean) == expected["mean"]
        # n! * T_n = 2^(n-1) n / ( (n-1) ((n/2)!)^2 binom(2n,n) )
        multiplier = F(
            2 ** (n - 1) * n, (n - 1) * factorial(n // 2) ** 2 * comb(2 * n, n)
        )
        assert str(mean * multiplier * (1 + 2 ** (n + 1))) == expected["charges_1_2"]
    return rows


def marked(word, c, a):
    n = len(word)
    d = sum(word)
    integer = lambda b, m: prod(range(b, b + 2 * m, 2))
    weights = [
        c0 * (integer(n + k, a + 1) - integer(n + k - 1, a + 1))
        for k, c0 in enumerate(c)
    ]
    q = sum(weights) * F(
        prod(integer(3, j) for j in word), (a + 1) * integer(2 * n + 1, d + a)
    )
    bound = (
        (a + 1)
        * integer(2 * n + 1, d + a)
        * factorial(n + 2 * d)
        // factorial(n)
        * rise(n, (d + 1) // 2)
    )
    assert bound.denominator == 1 and (bound * q).denominator == 1
    return q


def endpoint():
    tests = 0
    for n in range(2, 42, 2):
        for k in range(17):
            for a in range(19):
                value = sum(
                    comb(a, j) * rise(n + k, a - j) * rise(1, j) / (j + 1)
                    for j in range(a + 1)
                )
                assert (a + 1) * value == 2 * (
                    rise(n + k, a + 1) - rise(n + k - 1, a + 1)
                )
                tests += 1
    return tests


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ordered=moments(),
                weighted=endpoint(),
                denominator=9 * sum(t["ordered"] for t in sample["tests"]),
                samples=len(sample["samples"]),
            ),
            indent=2,
        )
    )
