"""Exact incoming and outgoing rank witnesses for invariant degree ten."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path
import json

from flint import fmpz_mat
import numpy as np


def partitions(n, maximum):
    if n == 0:
        yield ()
    for k in range(1, min(n, maximum) + 1):
        for p in partitions(n - k, k):
            yield (k, *p)


def dimension(n):
    total = Fraction()
    for parts in partitions(n, n):
        spin = Counter({0: 1})
        elementary = Counter({0: 1})
        for length in parts:
            for i, c in tuple(spin.items()):
                spin[i - length] += c
                spin[i + length] += c
            for i, c in tuple(elementary.items()):
                elementary[i + length] -= (-1) ** length * c
        for i in range(1, n + 1):
            elementary[i] -= elementary[i - 1]
        schur = int(fmpz_mat([[elementary[5 + j - i] for j in range(3)] for i in range(3)]).det())
        sign = (-1) ** (n - len(parts))
        centralizer = prod(parts) * prod(factorial(m) for m in Counter(parts).values())
        total += Fraction(sign * schur * (spin[0] - spin[1]), centralizer)
    return total


def parity(rows):
    signs = np.ones(len(rows), dtype=np.int64)
    for i, j in combinations(range(rows.shape[1]), 2):
        signs *= np.where(rows[:, i] < rows[:, j], 1, -1)
    return signs


@cache
def permutations_by_colour(colour):
    """List every nonzero permutation of pair factors and, at odd arity, a triple."""
    n = len(colour)
    residual = 3 * (n % 2)

    def generate(slots):
        if len(slots) == residual:
            if len({colour[i] for i in slots}) == residual:
                yield from permutations(slots)
            return
        for i, j in permutations(slots, 2):
            if colour[i] == colour[j]:
                for suffix in generate(tuple(k for k in slots if k not in (i, j))):
                    yield (i, j) + suffix

    choices = np.array(list(generate(tuple(range(n)))), dtype=np.int64)
    weight = parity(choices)
    if residual:
        weight *= parity(np.array(colour)[choices[:, -3:]])
    return choices, weight


@cache
def indices(n):
    subsets = list(combinations(range(n), 5))
    orders = np.array(list(permutations(range(5))), dtype=np.int64)
    radix = n ** np.arange(5, dtype=np.int64)
    words = np.asarray(subsets)[:, orders] @ radix
    return subsets, words, parity(orders), radix


def determinants(merged):
    n = len(merged[0])
    subsets, words, signs, _ = indices(n)
    table = np.zeros((n**5, len(merged)), dtype=np.int64)
    for j, row in enumerate(merged):
        values = np.array(
            [int(fmpz_mat([row[i] for i in s]).det()) for s in subsets], dtype=np.int64
        )
        table[words, j] = values[:, None] * signs
    return table


def verify(test):
    n = test["arity"]
    letters = test["colours"]
    columns = np.array(test["minor_products"], dtype=np.int64)
    samples = test["waves"]
    assert all(len(p) == n + 1 and not any(sum(q) for q in zip(*p)) for p in samples)
    _, _, _, radix = indices(n)
    result = np.zeros((len(samples), len(columns)), dtype=np.int64)
    size = bound = 0
    for i, j in combinations(range(n + 1), 2):
        if letters[i] == letters[j]:
            continue
        other = [k for k in range(n + 1) if k not in (i, j)]
        colour = (3 - letters[i] - letters[j], *(letters[k] for k in other))
        bracket = 1 if (letters[j] - letters[i]) % 3 == 1 else -1
        choices, signs = permutations_by_colour(colour)
        coefficient = signs * bracket * (-1) ** (i + j)
        size += len(choices)
        merged = [
            [list(map(sum, zip(row[i], row[j])))] + [row[k] for k in other] for row in samples
        ]
        table = determinants(merged)
        bound += int(abs(table).max()) ** 3 * len(choices)
        assert bound < 2**62
        for k, column in enumerate(columns):
            a, b, c = (table[choices[:, subset] @ radix] for subset in column)
            result[:, k] += coefficient @ (a * b * c)
    assert result.tolist() == test["values"]
    determinant = int(fmpz_mat(result.tolist()).det())
    assert determinant and str(determinant) == test["determinant"]
    print("d", n, "terms", size, "minor size", len(samples), "determinant", determinant)
    return len(samples)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("witnesses.json").read_text())
    assert [r["arity"] for r in data] == [9, 10]
    dims = list(map(dimension, (9, 10, 11)))
    assert dims == [16, 22, 12]
    ranks = list(map(verify, data))
    assert sum(ranks) == dims[1]
    print("dimensions", *dims, "ranks", *ranks, "cohomology dimension", dims[1] - sum(ranks))
