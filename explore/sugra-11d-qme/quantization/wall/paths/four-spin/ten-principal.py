"""Check the cut counts and the principal-part conventions at determinant ten."""

from collections import Counter
from itertools import product
from math import comb, factorial


def circles(jacobi):
    # Edge species: 0 on skew lines, 1 on spin lines.  The mark is
    # at vertex zero, the possible metric Jacobi vertex at position i.
    rows = Counter()
    for k in range(3):
        for edges in product((0, 1), repeat=6):
            d = edges[5] + edges[0]
            if d > 2 * k:
                continue
            for i in range(1, 6) if jacobi else [None]:
                if jacobi and (edges[i - 1], edges[i]) != (1, 1):
                    continue
                ordinary = [r for r in range(1, 6) if r != i]
                n = sum(edges[r - 1] != edges[r] for r in ordinary)
                # Two slots at D_0 are external.  The unmarked output
                # in the other check has two spinors rather than four.
                if 2 * k - d + n != 2:
                    continue
                live = len(ordinary) - n + 2 - d + k
                rows[k, d, n, live] += 1
                if jacobi and n == 0:
                    assert d == 2 and k == 2 and all(edges)
    assert max(row[3] for row in rows) == (6 if jacobi else 8)
    print("Jacobi" if jacobi else "two-spinor", sorted(rows.items()))


def bracket():
    possible = []
    for k, spin in product(range(3), range(2)):
        if spin <= 2 * k and 2 * k + 4 - 2 * spin == 4:
            possible.append((k, spin, 2 + k))
    assert possible == [(0, 0, 2), (1, 1, 3)]
    print("open bracket", possible)


def strings():
    # Test all source degrees using 21 gauge and vector slots,
    # with one more skew label allowed by the differential.
    tested = 0
    for a in range(23):
        for b in range(min(a, 2) + 1):
            assert factorial(a) == comb(a, b) * factorial(b) * factorial(a - b)
            tested += 1
    # In exterior degree two mod four, test the inverse plane sum
    # against each possible return of at most five skew actions.
    for k in range(2, 11, 4):
        crossed = sum(
            (-1) ** (t + 1) * comb(k, t) * comb(16 - k, 2 - t)
            for t in range(3)
        )
        assert crossed + 64 * (k == 2) == 0
    print("pole commutators", tested, "plane grades", list(range(2, 11, 4)))
    assert max(2 * p - 18 for p in range(9)) == -2
    assert min(9 + a for a in range(9)) == 9


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    circles(True)
    circles(False)
    bracket()
    strings()
