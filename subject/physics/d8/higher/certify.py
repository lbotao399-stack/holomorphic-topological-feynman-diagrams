"""Cohomology in nine dimensions for sl3. Exact arithmetic, no fitted ranks."""

import sys
from dimensions import dimension
from words import generate, samples, check, matrix, pivots

Z = [
    (-1, ((2, 2, 2, 3), (1, 6, 1, 3, 5, 2, 4, 4, 2))),
    (-1, ((2, 2, 2, 3), (1, 1, 4, 6, 2, 3, 2, 5, 4))),
    (2, ((2, 2, 2, 3), (3, 6, 1, 1, 6, 4, 4, 2, 1))),
    (1, ((2, 2, 5), (6, 4, 2, 2, 1, 1, 6, 1, 5))),
]

# k, source length, transpose eigenvalue, source words, off-diagonal tests,
# tests with one diagonal. Only the positive ranks need certificates.
TESTS = [
    (2, 5, -1, 8, 0, 2),
    (2, 7, 1, 14, 6, 0),
    (3, 5, -1, 8, 4, 0),
    (3, 6, 1, 16, 6, 0),
    (3, 6, -1, 12, 5, 0),
    (3, 7, 1, 32, 25, 0),
    (3, 7, -1, 24, 12, 0),
    (3, 8, 1, 55, 35, 5),
    (3, 8, -1, 96, 44, 0),
    (3, 9, 1, 28, 22, 0),
    (3, 9, -1, 60, 84, 0),
    (3, 10, 1, 55, 18, 0),
    (3, 10, -1, 18, 12, 0),
    (3, 11, 1, 18, 12, 5),
]


def determinant(mat):
    # Use the row and column order returned by pivots.
    p = 1009
    a = [list(x) for x in mat]
    d = 1
    for i in range(len(a)):
        val = a[i][i] % p
        assert val
        d = d * val % p
        inv = pow(val, -1, p)
        for j in range(i + 1, len(a)):
            q = a[j][i] * inv % p
            for u in range(i + 1, len(a)):
                a[j][u] -= q * a[i][u]
    return d


def lower(mat):
    rows, cols = pivots(mat)
    assert len(rows) == len(cols)
    square = [[mat[i][j] for j in cols] for i in rows]
    return len(rows), determinant(square)


def combine(mat):
    return [sum(x * w[0] for x, w in zip(row, Z, strict=True)) for row in mat]


def main(binary):
    assert all(1009 % i for i in range(2, 32))
    values = {}
    for k, n, s, r, t, u in TESTS:
        data = list(generate(n, k, r))
        check(data)
        physical = (k, n, s) == (3, 9, -1)
        pts = list(samples(n + 1, t, span=1 if physical else 5))
        pts += list(samples(n + 1, u, diagonals=1))
        mat = matrix(binary, k, data, pts, charge=s, exact=physical)
        values[k, n, s] = lower(mat)
        if physical:
            # The 41 columns that are independent on these points exhaust
            # the whole negative image by the adjacent bound below.
            test = matrix(binary, k, [w for _, w in Z], pts, charge=-1, exact=True)
            assert not any(combine(test))
    remaining = {}
    print("k n dimension rank(+) minor(+) rank(-) minor(-) remainder")
    for k in (2, 3):
        prev = 0
        for n in range(5, 4 * k + 1):
            d = dimension(n, k)
            plus = values.get((k, n, 1), (0, 0))
            minus = values.get((k, n, -1), (0, 0))
            r = plus[0] + minus[0]
            remaining[k, n] = d - r - prev
            assert d >= r + prev
            print(k, n, d, *plus, *minus, d - r - prev)
            prev = r
    assert {k: v for k, v in remaining.items() if v} == {(2, 8): 1, (3, 9): 1}
    # An extra direction at n=9 cannot be a boundary.
    pts = (
        list(samples(9, 80))
        + list(samples(9, 18, diagonals=1))
        + list(samples(9, 8, diagonals=2))
    )
    boundaries = matrix(binary, 3, list(generate(8, 3, 96)), pts, charge=-1)
    z = combine(matrix(binary, 3, [w for _, w in Z], pts, False, -1))
    br = lower(boundaries)
    aug = lower([a + [b] for a, b in zip(boundaries, z, strict=True)])
    assert (br[0], aug[0]) == (39, 40)
    print("dZ at all 84 integral tests = 0")
    print("negative boundaries and augmented ranks with minors", br, aug)
    for k, length in [(2, 8), (3, 9)]:
        incoming = 0
        for n in range(5, 11 if k == 3 else 9):
            d = dimension(n, k, positive=False)
            outgoing = d - incoming - int(n == length)
            assert outgoing >= 0
            print("full k n dim in out", k, n, d, incoming, outgoing)
            incoming = outgoing
    print("H7 at degree 8 = 0. H9 and H10 at degree 12 = 1 and 0.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions")
    main(sys.argv[1])
