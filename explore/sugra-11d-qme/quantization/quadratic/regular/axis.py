"""Ordinary top exterior coefficient and its scalar Laurent pullback."""

import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import factorial, prod


@cache
def partitions(n, total, least=1):
    if not n:
        return [()] if not total else []
    return [
        (i,) + rest
        for i in range(least, total // n + 1)
        for rest in partitions(n - 1, total - i, i)
    ]


def action(j, a):
    """Replace Y_r by (r+1) times the coefficient of y^(r+1) in H^(j+1)."""
    out = Counter()
    for i, r in enumerate(a):
        for b in partitions(j + 1, r + 1):
            copies = factorial(j + 1) // prod(factorial(k) for k in Counter(b).values())
            out[tuple(sorted(a[:i] + a[i + 1 :] + b))] += copies * (r + 1)
    return out


def top():
    words = partitions(5, 18)
    constraints = []
    for j in range(4):
        for a in partitions(5 - j, 17):
            v = action(j, a)
            if j == 1:
                v[(1,) + a] -= 2
            constraints.append(({w: v[w] for w in words if v[w]}, 0))
    anchors = [((1, 1, 2, 6, 8), -7), ((1, 1, 3, 3, 10), 4), ((1, 2, 3, 3, 9), 1)]
    basis = {}

    def insert(v, x):
        row = {w: Fraction(r) for w, r in v.items()}
        x = Fraction(x)
        while row:
            p = min(row)
            c = row.pop(p)
            if p not in basis:
                basis[p] = ({k: b / c for k, b in row.items()}, x / c)
                return
            a, y = basis[p]
            x -= c * y
            for w, b in a.items():
                row[w] = row.get(w, 0) - c * b
                if not row[w]:
                    del row[w]
        assert not x

    for a, c in constraints:
        insert(a, c)
    assert (len(constraints), len(words), len(basis)) == (118, 57, 54)
    print(
        "Ordinary relations, quintics, rational rank",
        len(constraints),
        len(words),
        len(basis),
    )
    for w, c in anchors:
        insert({w: 1}, c)
    assert len(basis) == len(words)
    values = {}
    for p in sorted(basis, reverse=True):
        v, x = basis[p]
        values[p] = x - sum(b * values[j] for j, b in v.items())
    for a, c in constraints:
        assert sum(r * values[w] for w, r in a.items()) == c
    assert [values[w] for w, _ in anchors] == [-7, 4, 1]
    print(
        "Functional on the three indicated monomials", *(values[w] for w, _ in anchors)
    )
    return values


def regular_part(j, p, a):
    """Top exterior coefficient of the differential of a lifted Laurent word."""
    c = Fraction((-1) ** j * factorial(2 * j + 1), 4**j * factorial(j) ** 2 * (j + 1))
    out = Counter()
    for w, r in action(j, a).items():
        if w[:p] == (1,) * p:
            out[w[p:]] += c * r
    if j == 1 and p == 1:
        out[a] += Fraction(3, 2) * (p + 1)
    return out


def main():
    ell = top()
    count = 0
    data = []
    for i, j in combinations((1, 2, 3), 2):
        length = i + j - 1
        for p in range(1, max(1, (17 - 3 * length) // 2) + 1):
            for a in partitions(length + p, 17 + p, 2 if p == 1 else 3):
                count += 1
                b = regular_part(6 - i - j, p, a)
                v = sum(c * ell[w] for w, c in b.items())
                if v:
                    c = v.numerator * pow(v.denominator, -1, 251) % 251
                    data.append((c, p, i, j, len(a), *a))
    print(
        "Normalized words, nonzero rational entries, nonzero modulo 251",
        count,
        len(data),
        sum(bool(r[0]) for r in data),
    )
    assert count == 91 and len(data) == 85
    if len(sys.argv) == 2:
        with open(sys.argv[1], "w", encoding="ascii") as out:
            for row in data:
                print(*row, file=out)


if __name__ == "__main__":
    main()
