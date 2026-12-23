"""The one- and two-pair calculation at a distinct cyclic resonance."""

import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add
from resonances import check, dimensions


def determinant(rows):
    n = len(rows)
    total = 0
    for permutation in permutations(range(n)):
        inversions = sum(
            v > w for i, v in enumerate(permutation) for w in permutation[i + 1 :]
        )
        term = (-1) ** inversions
        for i, j in enumerate(permutation):
            term *= rows[i][j]
        total += term
    return total


def one_pair(d):
    # Printed determinants, evaluated as polynomials of degree at most 12.
    a, b = Fraction(d + 2, 2), Fraction(d + 1, 2)
    c, e, f = d + 2, d + 3, 2 * d + 2
    even = [[c, -a * f], [e, -b * f]]
    odd = [[c, -a * (d + 1) * f], [-e, -b * d * f]]
    mixed = [
        [c, 0, -a * (d + 1) * f, 0],
        [0, e, -b * d * f, 0],
        [0, c, a * d * f, -a * f],
        [e, 0, b * (d - 1) * f, -b * f],
    ]
    assert determinant(even) == 2 * (d + 1) * (d + 2)
    assert determinant(odd) == -((d + 1) ** 2) * (d + 2) * (2 * d + 3)
    assert determinant(mixed) == 2 * (d + 1) ** 3 * (d + 2) ** 2 * (2 * d + 3)


def chains(occupations):
    for word in occupations:
        for mask in range(1 << len(word)):
            even = tuple(sorted(w for i, w in enumerate(word) if not mask >> i & 1))
            odd = tuple(sorted(w for i, w in enumerate(word) if mask >> i & 1))
            if len(set(odd)) == len(odd):
                yield odd, even


def boundary(word, table):
    x, y = word
    for i, first in enumerate(x):
        for j in range(i + 1, len(x) + len(y)):
            second = (x + y)[j]
            if (first, second) not in table:
                continue
            letter, coeff = table[first, second]
            odd = x[:i] + x[i + 1 :]
            if j < len(x):
                odd = odd[: j - 1] + odd[j:]
                if letter in odd:
                    continue
                coeff *= (-1) ** (i + j + 1 + sum(t < letter for t in odd))
                odd = tuple(sorted(odd + (letter,)))
                even = y
            else:
                even = tuple(sorted(y[: j - len(x)] + y[j - len(x) + 1 :] + (letter,)))
                coeff *= (-1) ** i
            if letter in ("J", "K"):
                # Projection at x=y=0, a=0, u_1=0. B odd gives e.
                if "E" in odd + even or "F" in odd + even or "H" in odd or "A" in odd:
                    continue
                even = tuple(t for t in even if t not in "AB")
            yield (odd, even), coeff


def two_pairs(occupations, expected):
    basis = sorted(set(chains(occupations)))
    table = {}

    def bracket(i, j, k, c):
        table[i, j] = k, c
        table[j, i] = k, -c

    bracket("H", "A", "E", -2)
    bracket("H", "B", "F", 2)
    bracket("A", "E", "C", 1)
    bracket("B", "F", "D", -1)
    # The J and K output rows absorb the nonzero constants N and N+1.
    bracket("A", "B", "J", 1)
    bracket("A", "F", "K", 1)
    bracket("E", "B", "K", 1)
    inside, stacked, columns = {}, {}, {}
    for word in basis:
        col = Counter()
        for row, c in boundary(word, table):
            col[row] += c
        columns[word] = col
        add(inside, Counter({k: t for k, t in col.items() if k in basis}))
        add(stacked, col.copy())
    for col in columns.values():
        square = Counter()
        for k, t in col.items():
            if k in columns:
                for j, b in columns[k].items():
                    square[j] += t * b
        assert not any(square.values())
    answer = len(basis), len(inside), len(stacked)
    print("Words", *occupations, "dimension internal stacked", *answer)
    assert answer == expected


def main():
    for d in range(2, 15):
        one_pair(d)
    print("One pair: three determinant identities at 13 distinct arguments")
    two_pairs(["AABB"], (4, 0, 2))
    two_pairs(["AABBH", "AEBB", "AABF", "CBB", "DAA"], (32, 14, 16))
    for r in range(1, 4):
        for h, value in enumerate(dimensions(3, r, 2 * r)[2]):
            if value:
                assert check(3, r, h) == (value, value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
