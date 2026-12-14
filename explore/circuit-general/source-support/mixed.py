"""All minimal plane words by counts. Independent of the fixed-edge sign test."""

from functools import cache
from itertools import combinations_with_replacement
import json
from math import comb, factorial

from flint import fmpq as Q

import diamonds


def weights(m, degree):
    # (m)_degree * binomial(3m+1,k)/binomial(m,k) without denominators
    z = [factorial(m) // factorial(m - degree)]
    for j in range(degree):
        z.append(z[-1] * (3 * m + 1 - j) // (m - j))
    return z


def multiply(p, r, L):
    return (
        [(r + 1) * p[0]] + [(r + 1) * x + L * y for x, y in zip(p[1:], p)] + [L * p[-1]]
    )


def value(m, blocks):
    direct = m
    p = [1]
    factor = Q(-1, 3) ** m
    for a, b, c in blocks:
        r = a + b + c
        direct -= r
        L = a - c if b == 0 else -r - 4
        p = multiply(p, r, L)
        factor *= Q(
            factorial(r) * factorial(b) * factorial(a + 1), factorial(b + a + 2)
        )
    factor *= Q(1, 2) ** (m - len(blocks))
    factor *= Q(factorial(direct + 1) * factorial(m), factorial(3 * m + 1))
    z = weights(m, len(blocks))
    return factor * Q(sum(x * y for x, y in zip(z, p)), z[0])


def read_word(tup):
    rows = {}
    for v in tup:
        if v:
            i, e = divmod(v - 1, 4)
            rows.setdefault(i, [0, 0, 0])[[0, 1, 1, 2][e]] += 1
    return value(len(tup), list(rows.values()))


@cache
def neutral(avail, slots):
    # All remaining slots either direct or in balanced short/end pairs.
    if not avail or slots < 2:
        return 1
    return sum(
        comb(slots, 2 * j) * comb(2 * j, j) * neutral(avail - 1, slots - 2 * j)
        for j in range(slots // 2 + 1)
    )


def census(m):
    # One item per *nonneutral* class, sorted by the number of slots.
    types = []
    for r in range(1, m + 1):
        types.append((r, -r - 4, 4**r - 2**r))
        types.extend((r, 2 * j - r, comb(r, j)) for j in range(r + 1) if 2 * j != r)
    z = weights(m, m)
    n = 0
    zero = 0
    all_words = 0
    absent = []
    used = []

    def visit(p, left, start, ways, multiplicity):
        nonlocal n, zero, all_words
        n += 1
        count = ways * neutral(m - len(used), left)
        all_words += count
        if sum(x * y for x, y in zip(z, p)) == 0:
            absent.append([list(used), count])
            zero += count
        for j in range(start, len(types)):
            r, L, w = types[j]
            if r > left:
                break
            rep = multiplicity + 1 if j == start else 1
            total, rem = divmod(ways * (m - len(used)) * comb(left, r) * w, rep)
            assert not rem
            used.append((r, L))
            visit(multiply(p, r, L), left - r, j, total, rep)
            used.pop()

    visit([1], m, 0, 1, 0)
    assert all_words == (4 * m + 1) ** m
    return dict(m=m, patterns=n, all_words=all_words, zero=zero, classes=absent)


def main():
    comparisons = 0
    for m in range(1, 5):
        for tup in combinations_with_replacement(range(4 * m + 1), m):
            assert read_word(tup) == diamonds.word(
                tuple(v - 1 if v % 4 == 3 else v for v in tup)
            )
            comparisons += 1
    table = [census(m) for m in range(1, 17)]
    assert [t["m"] for t in table if t["zero"]] == [13, 16]
    assert table[12]["zero"] == 17982537693120
    examples = []
    for a in range(1, 101):
        m = 6 * a * (a + 1) + 1
        p = multiply(multiply([1], 3 * a, -a), 3 * a + 1, -a - 1)
        z = weights(m, 2)
        assert not sum(x * y for x, y in zip(z, p))
        if a <= 3:
            assert not value(m, [(a, 0, 2 * a), (a, 0, 2 * a + 1)])
            assert value(m, [(a, 0, 2 * a), (a + 1, 0, 2 * a)])
            examples.append([m, 6 * a * a, p, z])
    return dict(comparisons=comparisons, census=table, witnesses=examples)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
