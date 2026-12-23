"""Repeated eigenvalues and the first cubic jet on the nonlinear normal family."""

import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear
from resonances import split_table, support, terms


@cache
def partitions(index, length, start=1):
    if not length:
        return ((),) if not index else ()
    return tuple(
        (i,) + row
        for i in range(start, index // length + 1)
        for row in partitions(index - i, length - 1, i)
    )


def monomials(r, h, length):
    for indices in partitions(r, length):
        if len(set(indices)) < h + 1:
            continue
        for odd in combinations(sorted(set(indices)), h):
            even = list(indices)
            for i in odd:
                even.remove(i)
            yield tuple(even), odd


def column(k, even, odd):
    # The coefficient of v^k. First apply delta, preserving the power of v.
    for i, j in enumerate(odd):
        yield (0, k, tuple(sorted(even + (j,))), odd[:i] + odd[i + 1 :]), (-1) ** i
    # H_0 is the linear coefficient v. Only n=0, j=1 differentiates it.
    if k and 1 not in odd:
        yield (1, 0, even, (1,) + odd), 4
    for i, a in enumerate(even):
        rest = even[:i] + even[i + 1 :]
        for j in range(1, a + 2):
            if j in odd:
                continue
            new = tuple(sorted(odd + (j,)))
            c = (-1) ** sum(t < j for t in odd) * j * (j + 1) * (a + 2)
            if not k:
                yield (1, a - j + 1, rest, new), c
            else:
                # Apply the negative spectral shift after taking the derivative.
                for shift in range(1, a - j + 2):
                    yield (
                        (1, a - j + 1 - shift, tuple(sorted(rest + (shift,))), new),
                        -c * (shift + 1),
                    )


def repeated(r, h, m):
    # A constant spectral term vanishes by the n=1 Euler equation.
    # For the next term use all coefficients in total length m+1.
    pivots = {}
    size = 0
    for k in (0, 1):
        for even, odd in monomials(r, h, m + 1 - k):
            row = Counter()
            for key, value in column(k, even, odd):
                row[key] += value
            add(pivots, row)
            size += 1
    assert size == len(pivots)
    return size


def cubic():
    modes, weights, charges, occupied = support(3, 4)
    splits = split_table(modes)
    columns = [[], []]
    # Exterior degree two in ker H, total length four including -v.
    for word in occupied:
        if sum(word) > 4:
            continue
        indices = [i for i, k in enumerate(word) if k]
        if len(indices) < 2:
            continue
        toric = all(not charges[i] for i in indices)
        if toric and sum(word) < 3:
            continue
        bracket = terms(word, indices, 2, weights, splits)
        parameter = linear(word, indices, 2, weights, modes, 0)
        for row, (_, coeff) in zip(bracket, parameter, strict=True):
            row.update(coeff)
            columns[int(toric and sum(word) == 3)].append(row)
    pivots = {}
    ranks = []
    for block in columns:
        for row in block:
            add(pivots, row)
        ranks.append(len(pivots))
    print("Cubic R=4 h=1 m=3 columns", *map(len, columns), "ranks", *ranks)
    assert (list(map(len, columns)), ranks) == ([43, 1], [25, 26])


def main():
    cubic()
    required = defaultdict(set)
    tests = {}
    for t in (27, 29, 31):
        for r in range(1, t // 2 + 1):
            for h in range(1, r):
                for m in range(h + 1, r + 1 - comb(h + 1, 2)):
                    # Pre-existing bounds before testing the first two orders.
                    v = 2 * m - 3 if h == 1 else 0
                    v += (r - m - v) % 2
                    lines = 6 + 6 * (h == 1 and r > 2 * m - 1)
                    degree = t - 2 * r - 2 * h + m - lines
                    if degree < 3 * v:
                        continue
                    if v == 1 and (h, r, m) not in tests:
                        tests[h, r, m] = repeated(r, h, m)
                    if v < 2:
                        v += 2
                    if (h, r, m) == (1, 4, 3):
                        degree -= 6
                    left = degree - 3 * v
                    for s in range(left // 3 + 1):
                        if left - 3 * s != 1:
                            required[h, r].add(s)
    print("Repeated h R m columns=rank")
    for (h, r, m), size in sorted(tests.items()):
        print(h, r, m, size)
    print("Remaining h R s through T=31")
    for (h, r), counts in sorted(required.items()):
        print(h, r, sorted(counts))
    assert required == {
        (1, 3): {0, 1, 2},
        (1, 4): {0, 1},
        (1, 5): {0},
        (2, 6): {0, 1},
        (2, 7): {0},
        (2, 8): {0, 1},
        (2, 9): {0},
        (2, 11): {0},
    }
    for t in (27, 29, 31):
        print("Scalar T R weight maximum plane degree", t, 1, 2 * (t - 1), 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
