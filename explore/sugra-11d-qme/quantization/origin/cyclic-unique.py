"""Ranks at the first possible index of a distinct cyclic resonance."""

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
            if letter in ("X", "Y", "Z"):
                # Projection at x=y=0, a=0, u_1=0. B odd gives e.
                if set("EFGH") & set(odd + even) or "R" in odd or "A" in odd:
                    continue
                even = tuple(t for t in even if t not in "AB")
            yield (odd, even), coeff


def two_pairs(occupations, expected):
    basis = sorted(set(chains(occupations)))
    table = {}

    def bracket(i, j, k, c):
        table[i, j] = k, c
        table[j, i] = k, -c

    bracket("A", "E", "C", 1)
    bracket("B", "F", "D", -1)
    bracket("A", "G", "I", 2)
    bracket("B", "H", "J", -2)
    bracket("R", "A", "E", -2)
    bracket("R", "B", "F", 2)
    bracket("R", "E", "G", -2)
    bracket("R", "F", "H", 2)
    bracket("R", "C", "I", -4)
    bracket("R", "D", "J", 4)
    bracket("S", "A", "G", -3)
    bracket("S", "B", "H", 3)
    bracket("A", "B", "X", 1)
    bracket("A", "F", "Y", 1)
    bracket("E", "B", "Y", 1)
    bracket("A", "H", "Z", 1)
    bracket("G", "B", "Z", 1)
    bracket("E", "F", "Z", 1)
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
    assert answer == expected
    print("Words", *occupations, "dimension internal stacked", *answer)


def one_pair(d):
    c = [d + 2 + i for i in range(3)]
    j = [d + 2 - i for i in range(3)]
    a = [Fraction(k + 1, 2) for k in j]
    t = 2 * d + 3
    even = [[c[0], 0, -a[0] * t], [0, c[1], -a[1] * t], [c[2], 0, -a[2] * t]]
    odd = [[c[0], -j[0] * a[0] * t], [0, -j[1] * a[1] * t]]
    mixed = [[0] * 5 for _ in range(6)]
    for n in range(3):
        mixed[n][n] = mixed[n + 3][2 - n] = c[n]
        mixed[n][3] = -j[n] * a[n] * t
        mixed[n + 3][3] = (j[n] - 1) * a[n] * t
        mixed[n + 3][4] = -a[n] * t
    assert determinant(even) == (d + 3) * t * (2 * d + 5)
    assert determinant(odd) == -Fraction((d + 1) * (d + 2) ** 2 * t, 2)
    assert determinant(mixed[:5]) == Fraction(
        d * (d + 2) ** 2 * (d + 3) * t**2 * (2 * d + 5), 2
    )


def second_page(d):
    # Every listed word has one odd slot first.
    n = d + 2
    a = (n, 0)
    b = (0, n)
    f = (1, n + 1)

    def tor(j):
        return (j + 1, j + 1)

    terms = [
        (1, (a, a, f, f)),
        (n + 1, (b, a, tor(1), tor(d + 1))),
        (-Fraction((n + 1) * (d + 2), 4), ((d, n + d), a, tor(1), tor(1))),
    ]
    answer = Counter()
    for coeff, word in terms:
        (i, j), *even = word
        for p, (x, y) in enumerate(even):
            row = tuple(sorted(even[:p] + even[p + 1 :] + [(i + x - 1, j + y - 1)]))
            answer[row] += coeff * Fraction(i * y - j * x, n)
    expected = {
        (tor(1), tor(d), tor(d + 1)): -n * (n + 1),
        (tor(1), tor(1), tor(2 * d)): Fraction((n + 1) * (d + 2) * (n + d), 4),
    }
    assert {key: v for key, v in answer.items() if v} == expected


def main():
    for d in range(3, 19):
        one_pair(d)
        second_page(d)
    print("Three minors and the second-page boundary at d=3,...,18")
    two_pairs(
        [
            "AGBB",
            "EEBB",
            "AABH",
            "AAFF",
            "AEBF",
            "AEBBR",
            "AABFR",
            "AABBS",
            "AABBRR",
            "CBF",
            "DAE",
            "IBB",
            "JAA",
            "CBBR",
            "DAAR",
            "CD",
        ],
        (132, 62, 64),
    )
    for n in (3, 4):
        r = 2 * n - 2
        for h, v in enumerate(dimensions(n, r, 2 * r)[2]):
            if v:
                assert check(n, r, h) == (v - int(h == 2), v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
