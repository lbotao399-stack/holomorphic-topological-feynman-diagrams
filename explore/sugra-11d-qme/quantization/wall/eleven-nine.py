"""Cutoffs of the simultaneous eleventh-order identity."""

from itertools import product
from math import comb


def inputs():
    for n, limit in ((10, 16), (11, 14)):
        rows = []
        for m in range(limit + 1):
            w = 2 * n + 1 - m
            h = m + 4 - w
            if min(w, h) < 0:
                continue
            assert h + 2 * w == 2 * n + 5
            if n == 11:
                assert h + 2 <= 15 and m <= 16
            rows.append((m, h, w))
        assert rows[-1] == ((16, 15, 5) if n == 10 else (14, 9, 9))
        print(n, "power vectors forms", rows)
    assert min(17 + 2 * (b - 1) - b for b in range(1, 29)) == 16
    for j in (11, 10, 9):
        terms = []
        for i in range(j, 14):
            x = 27 - 2 * i
            # Choose the gravitational leaves, without suppressing multiplicities.
            terms.append((x, i, i - j, comb(i, i - j)))
            assert x + 2 * (i - j) == 27 - 2 * j
        print("projection", j, "vectors forms shifts multiplicity", terms)
        assert terms[0] == (27 - 2 * j, j, 0, 1)
        assert all(x < terms[0][0] for x, *_ in terms[1:])


def test():
    tree = set()
    hexagon = set()
    for x in range(26):
        if x:
            for h in (x - 1, x + 1, x + 3):
                if h <= 9:
                    tree.add(x)
        if x <= 23:
            for extra in range(6):
                if x + extra <= 9:
                    hexagon.add(x)
    assert max(tree) == 10 and max(hexagon) == 9
    print("dJ0 needed through", max(tree), "spinor error through", max(hexagon))
    # No remaining cyclic gauge coefficient at degree 27 and h=9.
    counts = [
        sum(h + 2 * s + 4 * r + q == 27
            for s, r, q in product(range(14), range(7), range(19, 28)))
        for h in range(10)
    ]
    assert counts == [9, 6, 6, 4, 4, 2, 2, 1, 1, 0]
    print("gauge page through nine", counts)
    # Closed changes at determinant ten, including all substitutions,
    # retain their common wall power.
    for j in range(9, 13):
        for i in range(j + 1):
            h = 24 - 2 * j + 2 * i
            w = j - i
            m = h + w - 3
            assert m + w == 21 and h + 2 * w == 24
            assert (m <= 12) == (h <= 6)
    print("all closed changes at ten have wall power 21")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    inputs()
    test()
