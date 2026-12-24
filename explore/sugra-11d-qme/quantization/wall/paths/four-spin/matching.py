"""Endpoint, source, and contact cutoffs for the simultaneous ninth lift."""

from itertools import product
from math import comb


def marks():
    # Explicit letters and numbers of old two- and four-form spectators.
    for name, size, labels, relative in (
        ("E2", 2, 2, False),
        ("E4", 4, 4, False),
        ("B3 B3", 6, 2, True),
        ("B3 B5", 8, 2, True),
    ):
        rows = sorted(
            (s, r)
            for s, r in product(range(6), range(3))
            if 2 * s + 4 * r + size == 10
        )
        # For an undifferentiated remaining pair only odd m < 7 enter.
        n = labels + 5
        m = n if relative else min(n, 5)
        assert m <= 8 and n < 17 - m
        print(name, rows, "labels", n, "grade at most", m, "relation at", 17 - m)
    # Replacing one of three triples in the removed term by a bracket.
    assert 3 * 3 + 2 == 11
    assert 2 * 3 + 2 + 2 == 10
    # All external covariants are below the first relation in the contact.
    for j in range(6):
        for n, m in [(4 + 5 - j, 6), (2 + 5 - j, 7)]:
            assert n < 17 - m


def cone():
    # Excessive, extra one-row, ordinary first family.
    for h in range(9, 19):
        q = 18 - h
        for qc in range(0, q + 1, 2):
            assert 7 - h - qc < 2
            assert 6 - h - qc < 2
            # b + 2 - h - qc >= 0 and 18 <= 30 - b - h - qc
            assert h + qc - 2 > 12 - h - qc
    print("first possible cone primitive", 9, "local correction", 8)
    for h in range(9, 20):
        q = 19 - h
        for p in range(7, q + 1):
            minimum = 2 * p - 5 + 2 * (q % 2)
            if minimum <= q:
                assert (h, q, p) == (9, 10, 7)
                print("local high grade", h, q, p)
    for p, j, u in product(range(12), range(77), range(65)):
        if p - j + u <= 6:
            assert 2 * (17 - p + j) - 2 * u >= 22


def contacts():
    # The free eighth row contributes no term to the direct third
    # derivative with <=7 vectors. The theta cannot see discarded grades.
    for loops in (1, 2, 3):
        # With the full cycle space open, no positive-order bulk input
        # can occur. A non-articulating mark leaves a connected graph.
        valences = [k for k in range(2, 2 * loops + 1) if loops + 1 - k >= 0]
        if loops >= 2:
            assert (4 in valences) == (loops == 3)
    for order in range(65):
        for endpoints in (1, 2):
            assert 4 + endpoints + order < order + 7
    for j in (8, 7):
        outputs = []
        for i in range(j + 1):
            h = 24 - 2 * j + 2 * i
            w = j - i
            t = 21 - j + i
            assert h + 2 * w == 24 and w + t == 21
            assert sum(
                (-1) ** (i - k) * comb(j, k) * comb(j - k, i - k)
                for k in range(i + 1)
            ) == (i == 0)
            if h - 1 <= 9:
                outputs.append((h - 1, w + 2, t))
        print("closed change", j, "at eleven", outputs)
        assert outputs == ([(7, 10, 13)] if j == 8 else []) + [(9, 9, 14)]
    for h in range(1, 10, 2):
        assert max(h - 2, h + 2) < 17
        assert h + 2 * ((27 - h) // 2) == 27
    print("tenth pure / pair, eleventh pure, third derivative", 11, 9, 9, 7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    marks()
    cone()
    contacts()
