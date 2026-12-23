"""Exact finite checks for the absolute supported calculation."""

from itertools import combinations, product
from math import comb


def sign(indices):
    if len(set(indices)) != len(indices):
        return 0
    return (-1) ** sum(x > y for x, y in combinations(indices, 2))


def matrix(i, j):
    # x^0, ..., x^3, z, with z the fifth coordinate.
    return [
        [sign((r, i, j, 4, s)) if s != 4 else 0 for s in range(5)]
        for r in range(5)
    ]


def trace(a, b):
    return sum(a[r][s] * b[s][r] for r, s in product(range(5), repeat=2))


def check():
    matrices = [matrix(*pair) for pair in combinations(range(5), 2)]
    for i, a in enumerate(matrices):
        for j, b in enumerate(matrices):
            assert trace(a, b) == (-2 if i == j and any(map(any, a)) else 0)
    assert sum(any(map(any, a)) for a in matrices) == 6
    print("trace pairing: -2 on six horizontal directions, zero on four mixed")

    for m in range(129):
        for i in range(m + 1):
            target = comb(2 * m + 2, 2 * i + 1)
            du = (2 * i + 2) * (2 * i + 3) * comb(2 * m + 4, 2 * i + 3)
            j = m - i
            dw = (2 * j + 2) * (2 * j + 3) * comb(2 * m + 4, 2 * i + 1)
            assert du == dw == (2 * m + 4) * (2 * m + 3) * target
            assert -2 * (du + dw) == -4 * (2 * m + 4) * (2 * m + 3) * target
    print("Hodge recursion verified for 0 <= m <= 128")

    external = [5 * a + 7 * b + 9 * c for a, b, c in product(range(2), repeat=3)]
    # v >= 3 gives 8 + 3v > 12 already.
    assert 12 not in {11 + value for value in external}
    print("v = 1 offsets after d4:", sorted(11 + value for value in external))
    print("v >= 3 offsets after d4: >= 17")


if __name__ == "__main__":
    check()
