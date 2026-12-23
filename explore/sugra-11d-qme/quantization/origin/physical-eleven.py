"""Fixed-slice degrees and the short collision ranks of the eleventh residual."""

import sys
from collections import Counter
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear, rows_for, words
from resonances import split_table, support, terms


def rows(T, f, cap):
    plane = {
        -2: [2, 5],
        0: [0, 3, 4, 7],
        8: [7, 10],
        14: [9, 12],
        22: [9, 12],
        28: [11, 14],
        30: [12, 15],
        32: range(9, 30),
        34: range(7, 30),
    }
    result = []
    for R in range(cap + 1):
        w = 2 * (T - R)
        for n in plane.get(w, []):
            count = 5 - f + 2 * R - n
            if count >= 0:
                result.append((R, n, w, count))
    return result


def degrees():
    print("T, frame projection, R ceiling, then rows (R,n,w,h+a)")
    for f, cap, start, expected in (
        (
            3,
            5,
            7,
            {
                7: [(3, 7, 8, 1)],
                9: [(5, 7, 8, 5), (5, 10, 8, 2)],
                11: [(4, 9, 14, 1)],
                15: [(4, 9, 22, 1)],
            },
        ),
        (
            7,
            8,
            9,
            {
                9: [(5, 7, 8, 1)],
                11: [(7, 7, 8, 5), (7, 10, 8, 2)],
                13: [(6, 9, 14, 1)],
                15: [(8, 9, 14, 5), (8, 12, 14, 2)],
                17: [(6, 9, 22, 1)],
            },
        ),
        (10, 8, 13, {15: [(8, 9, 14, 2)]}),
    ):
        for T in range(start, 19, 2):
            t = rows(T, f, cap)
            print(T, f, cap, t)
            assert t == expected.get(T, [])
    # For the degree-three subgroup comparison the antecedent loses four degrees.
    assert rows(7, 3 + 4, 5) == []
    assert rows(9, 7 + 4, 7) == []
    print("Both degree-three antecedent lists are empty below the required ceilings")


def low_collision():
    r = 4
    modes, weights, _, _ = support(2, r)
    blocks = split_table(modes)
    sizes = Counter()
    maps = {}
    for j in (1, 2):
        for g, occ, idx in words(modes, weights, r, j):
            if g > 4:
                continue
            m = comb(len(idx) - 1, j - 1)
            sizes[j, g] += m
            if g > sum(occ):
                sizes[j, g - 1] -= m
            if g > 3:
                continue
            stacked = maps.setdefault((j, g), {})
            for col, (e, b) in zip(
                terms(occ, idx, j, weights, blocks),
                linear(occ, idx, j, weights, modes, -1),
                strict=True,
            ):
                add(stacked, rows_for(e, b, col))
    print("Collision R=4: exterior degree J dimension incoming outgoing")
    rank = Counter()
    for j in (1, 2):
        for g in range(j, 4):
            matrix = maps.get((j, g), {})
            rank[j, g] = sum(1 for k in matrix if not k[0])
            a, b = rank[j - 1, g - 1], rank[j, g]
            print(j, g, sizes[j, g], a, b)
            assert a + b == sizes[j, g]
    assert sizes[1, 2] == 1 and sizes[2, 3] == 2


def estimates():
    for j in range(1, 101):
        d = 1 + 2 * (j // 3)
        assert 4 * j >= 3 * d
    for steps in range(1, 5):
        for active in range(1, steps + 1):
            for homotopies in range(active):
                assert 4 + 1 + 2 * (active - 1) - homotopies > 4
    for index in range(6):
        assert 2 * (index + 1) + 2 > 2 * index + 2
    print("Single index increase forces strictly positive normal count increase")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    degrees()
    low_collision()
    estimates()
