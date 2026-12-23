"""Independent multiplicities and rational scalar action for the repeated root."""

from collections import Counter
from fractions import Fraction
from math import comb, prod
from pathlib import Path


def coefficients():
    # Expand the recursion by the stage producing the inhomogeneous term.
    count = 0
    for j in range(46):
        for s in range(46 - j):
            total = 1
            factor = 3
            for k in range(s):
                factor *= Fraction(1, 2 * (3 * (s - k + j) - 1))
                total += factor * comb(s, k + 1)
                factor *= 3 * (2 * k + 3)
            value = total / Fraction(3**s)
            assert value == prod(
                Fraction(6 * r + 7, 3 * (6 * r + 4)) for r in range(j, j + s)
            )
            for prime in (1009, 1013):
                assert value.denominator % prime and value.numerator % prime
            count += 1
    return count


def characters(limit):
    # Character of the positive-weight ring. Keys are weight, exterior degree,
    # sum of second indices, commuting length. No Laurent truncation.
    data = Counter({(0, 0, 0, 0): 1})
    for s in range(1, (limit + 1) // 3 + 1):
        cost = 3 * s - 1
        data.update(
            {
                (w + cost, m + 1, j + s, k): d
                for (w, m, j, k), d in data.items()
                if w + cost <= limit
            }
        )
    for j in range((limit + 2) // 3 + 1):
        for i in range(max(0, 3 - 3 * j), limit + 3 - 3 * j):
            cost = i + 3 * j - 2
            terms = Counter()
            for (w, m, r, k), d in data.items():
                for a in range(1, (limit - w) // cost + 1):
                    terms[w + cost * a, m, r + j * a, k + a] += d
            data.update(terms)
    return data


def blocks():
    cases = []
    for h in (0, 5, 7, 12):
        n = 1
        while 4 * (n * (3 * n + 1) // 2 + 2) <= 107 + 3 * (h + n):
            if (107 + 3 * (h + n)) % 4 == 0:
                cases.append((h, n, (107 + 3 * (h + n)) // 4, (109 + h + n) // 4))
            n += 1
    data = characters(max(w - 2 for _, _, w, _ in cases))
    for h, n, weight, charge in cases:
        counts = Counter()
        for (w, m, j, k), d in data.items():
            if abs(m - n) > 1 or (3 * j - charge) % 2:
                continue
            length = (3 * j - charge) // 2
            if not -weight - 1 <= length <= weight - 4 - n * (3 * n + 1) // 2:
                continue
            for p in range(1, (weight - w) // 2 + 1):
                pole = weight + 1 - w - 2 * p
                t = length - k + p + pole
                if t >= 0 and (pole == 1 or t == 0):
                    counts[j, length, m] += d
        yield (
            (h, n, weight, charge),
            {
                (j, N): tuple(counts[j, N, degree] for degree in (n - 1, n, n + 1))
                for j, N, m in counts
                if m == n
            },
        )


def parse(path):
    out = {}
    for line in path.read_text().splitlines():
        row = line.split()
        if row[0] == "frame":
            key = tuple(map(int, row[1::2]))
            assert key not in out
            out[key] = {}
        elif row[0].isdecimal():
            j, N, a, b, c, left, right, gap = map(int, row)
            assert left + right == b and gap == 0 and left <= a and right <= c
            assert (j, N) not in out[key]
            out[key][j, N] = (a, b, c)
    return out


print("rational coefficients", coefficients())
expected = dict(blocks())
for prime in (1009, 1013):
    assert parse(Path(__file__).with_name(f"cusp{prime}.log")) == expected
for key, values in expected.items():
    print(
        "frame exterior weight charge",
        *key,
        "blocks",
        len(values),
        "dimensions",
        *(sum(c) for c in zip(*values.values())),
    )
