"""Ordinary input rows and collision grades in the order-eleven difference."""

import runpy
import sys
from collections import Counter
from pathlib import Path

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder))
from doubles import add, linear, rows_for, words
from resonances import split_table, support, terms

rows = runpy.run_path(str(folder / "physical-eleven.py"))["rows"]


def enumeration():
    expected = {
        7: [(3, 7, 8, 4), (3, 10, 8, 1)],
        9: [(2, 9, 14, 0)],
        11: [(4, 9, 14, 4), (4, 12, 14, 1)],
        13: [(2, 9, 22, 0)],
        15: [(4, 9, 22, 4), (4, 12, 22, 1)],
        17: [(3, 11, 28, 0)],
    }
    print("T and (R, planar degree, planar weight, exterior normal degree)")
    for t, check in expected.items():
        test = rows(t, 0, 4)
        assert test == check
        print(t, test)
    for n, linear_max in ((2, 3), (3, 1)):
        for r, _, _, count in rows(7, 0, 8):
            if r == 3:
                if count == 4:
                    assert sum(support(n, r)[1][:5]) > 2 * r
                continue
            weights = support(n, r)[1]
            assert sum(weights[: count - linear_max]) > 2 * r
    print("Order five: exterior degree four at a=0 and all R>4 excluded")


def grade_ranks(n, r):
    modes, weights, _, balanced = support(n, r)
    blocks = split_table(modes)
    if n == 2:
        it = words(modes, weights, r, 1)
    else:
        it = ((sum(o), o, [i for i, k in enumerate(o) if k]) for o in balanced)
    count = Counter()
    tables = {j: {} for j in range(1, 4)}
    for g, occ, idx in it:
        if g > 4:
            continue
        count[g] += 1
        if n == 2 and g > sum(occ):
            count[g - 1] -= 1
        if g > 3:
            continue
        (col,) = terms(occ, idx, 1, weights, blocks)
        if n == 2:
            ((e, b),) = linear(occ, idx, 1, weights, modes, -1)
            col = rows_for(e, b, col)
        add(tables[g], col)
    result = []
    for j, table in tables.items():
        rank = sum(1 for k in table if not k[0]) if n == 2 else len(table)
        result.append((count[j], rank))
    print(n, r, result)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    enumeration()
    print("N R and (source dimension, outgoing rank) for J=1,2,3")
    assert grade_ranks(2, 2) == [(0, 0), (1, 1), (0, 0)]
    assert grade_ranks(2, 3) == [(0, 0), (0, 0), (2, 2)]
    assert grade_ranks(3, 2) == [(1, 1), (3, 2), (1, 1)]
    assert grade_ranks(3, 3) == [(1, 1), (4, 4), (6, 5)]
