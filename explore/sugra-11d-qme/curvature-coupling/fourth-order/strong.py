"""Orbit bounds and signed balanced planar differential for the relative comparison."""

import sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    source = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1]
        / "third-order"
        / "uniqueness"
        / "weight25"
    )
    sys.path.insert(0, str(source.resolve()))
    from stabilizer import full, planar, refined


def normal_dimensions(c):
    return sum(1 for j in range(c // 3 + 1) if (c - 3 * j) % 2 == 0)


def planar_terms(n, r, j):
    if j:
        if n == 0 and r == 0:
            return {1: 1} if j == 1 else {0: 1}
        if n == 1 and r == 1 and j == 1:
            return {2: 1}
        return {}
    data = planar(n, r)
    return {x: k - data[x + 2] for x, k in data.items() if x >= 0 and k > data[x + 2]}


def normal_bound(u, c, a):
    if a == 6 and u == 0:
        # Top shear cohomology is dual to the polynomials on the traceless block.
        count = normal_dimensions(c)
        assert full(0, c, 6) - full(0, c - 1, 6) == Counter({0: count}) or count == 0
        return Counter({0: count})
    return full(u, c, a) + full(u - 1, c, a - 1)


def estimate(t, extra, lower=2):
    d = t + 11 + extra
    counts = Counter()
    for m in range(d - 4 - lower + 1):
        ell = d - 4 - m
        for n in range(m + 1):
            for j in range(3):
                for u in range(m - n + 1):
                    c = m - n - u
                    a = u + 3 * c - 3 * t - 3 * ell - 3 * j
                    if a < 0 or a > 6:
                        continue
                    r = t - ell - 2 * j + c
                    short = 7 + extra - 2 * ell - n - j
                    assert a == 3 * short - 2 * u and r == 2 * t + short - u - j
                    assert m + 2 * r + u + c - (2 - j) + (6 - a) == d + 5 * t
                    assert 3 * (r - 2 + j) + u + 6 - a == 6 * t
                    if r < 0:
                        continue
                    if n < 2 and r != n or j and n >= 2:
                        continue
                    if n >= 2 and r < max(n, 2 * n - 4):
                        continue
                    p = planar_terms(n, r, j)
                    labels = normal_bound(u, c, a)
                    value = sum(k * labels[x] for x, k in p.items())
                    if value:
                        counts[m, n, r, u, c, a, j] += value
    return counts


def area(p, q):
    return p[0] * q[1] - p[1] * q[0]


def planar_bracket(h):
    waves = [(1, 0), (0, 1), (1, 2), (-2, -3)]
    assert tuple(map(sum, zip(*waves))) == (0, 0)
    full_value = 0
    positive = 0
    ordered = []
    for i, j in combinations(range(4), 2):
        p, q = waves[i], waves[j]
        x, y = [v for k, v in enumerate(waves) if k not in (i, j)]
        z = (-1) ** (i + j) * area(p, q)
        ordered.append(z * area(x, y) ** h)
        # For each cyclic lift expand [merged,x]^a [x,y]^b [y,merged]^c.
        # The bracket factor adds one momentum power in each member of the pair.
        for a, b, c in [(h - 4, 2, 2), (2, h - 4, 2), (2, 2, h - 4)]:
            for left in range(a + 1):
                for right in range(c + 1):
                    piece = (
                        z
                        * comb(a, left)
                        * comb(c, right)
                        * area(x, y) ** b
                        * area(p, x) ** left
                        * area(q, x) ** (a - left)
                        * area(y, p) ** right
                        * area(y, q) ** (c - right)
                    )
                    full_value += piece
                    if min(left + right, a + c - left - right) >= 2:
                        positive += piece
    assert full_value == positive == 3 * sum(ordered)
    assert sum(ordered) == 4 * 2**h - 3**h - 5 < 0
    return ordered


def compare():
    for t in range(3, 32, 2):
        # The elementary support condition excludes all earlier d at once.
        for extra in range(-3, 3):
            entries = estimate(t, extra)
            expected = Counter()
            if extra == 2:
                expected[t + 7, 3, 2 * t + 2, 0, t + 4, 6, 0] = normal_dimensions(t + 4)
            assert entries == expected, (t, extra, entries, expected)
            if t <= 5 and extra >= 0:
                print(
                    "weight",
                    5 * t,
                    "degree",
                    t + 11 + extra,
                    "off diagonal",
                    sum(entries.values()),
                )
        terms = planar_bracket(t + 4)
        if t <= 5:
            print("planar", t + 4, "pair terms", *terms, "sum", sum(terms))
    print("support and planar tests for odd T from 3 through 31")
    assert not estimate(5, -5, 1)
    # Length six in weight25/rows.log lists the coefficient with sign (-1)^(6+5).
    line = next(
        line
        for line in (source / "rows.log").read_text().splitlines()
        if line.startswith("by length ")
    )
    chi = -int(line.split()[2 + 6])
    bound = [sum(v for _, v in refined(6, b, 5)) for b in range(1, 8)]
    assert chi == 2 and bound == [0, 0, 0, 1, 17, 22, 4]
    endpoint = chi + sum((-1) ** i * v for i, v in enumerate(bound))
    assert endpoint == 0
    print("weight 25 degree 11 Euler", chi, "positive b", *bound, "bound", endpoint)


if __name__ == "__main__":
    compare()
