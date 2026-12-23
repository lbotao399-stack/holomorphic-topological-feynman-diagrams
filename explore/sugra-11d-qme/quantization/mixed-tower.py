"""Finite arithmetic checks for mixed-tower.md."""

from fractions import Fraction
from itertools import pairwise
from math import factorial
from pathlib import Path
from runpy import run_path

regular = run_path(str(Path(__file__).with_name("mixed-regular.py")))
basis, differential = regular["basis"], regular["differential"]
inv, add, mod = regular["inv"], regular["add"], regular["MOD"]


def rank(source, target):
    where = {key: i for i, key in enumerate(target)}
    pivots = {}
    for key in source:
        column = {where[k]: v for k, v in differential(key, 100).items()}
        while column:
            i = min(column)
            if i not in pivots:
                pivots[i] = {k: v * inv(column[i]) % mod for k, v in column.items()}
                break
            add(column, pivots[i], -column[i])
    return len(pivots)


for m in range(1, 65):
    radial = Fraction(2 * m * (2 * m + 1), factorial(2 * m + 1))
    assert radial == Fraction(1, factorial(2 * m - 1))
print("normalized radial steps", m)

D = []
for e, s, odd, pair in regular["letters"](160):
    assert (2 * s - e) % 4 == odd
    if odd:
        p, t = pair
        assert 2 * s - 5 * e == 25 - 8 * p - 12 * t
        D.append(2 * s - 5 * e)
    else:
        j, r = pair
        assert 2 * s - 5 * e == 12 - 12 * j - 4 * r <= 0
D.sort(reverse=True)
assert D[:4] == [9, 1, -3, -7]
print("largest exterior values", *D[:4])

for T in range(1, 402, 2):
    for n in range(1, 41, 4):
        for eps in (0, 1):
            v = n - eps
            if (T + v) % 2 or T < v * (v - 1) // 2:
                continue
            assert eps == 0
            m = (3 * v + eps - 3) // 4
            assert 4 * T - 3 * v - eps == 4 * T - 3 - 4 * m
            assert m == 3 * (n - 1) // 4
            assert not m or 2 * m <= T - 3
        if n > 1:
            m = (10 * T - 14 + sum(D[: n - 1])) // 20
            assert 2 * m <= T - 3
print("radial inequalities through T", T)

for T in (3, 5):
    for m in range(1, T):
        e = 4 * T - 3 - 4 * m
        spaces = [basis(T, e + 1 - i, {i}) for i in range(3)]
        ranks = [rank(src, dst) for src, dst in pairwise(spaces)]
        assert sum(ranks) == len(spaces[1])
        print("H1", T, m, *map(len, spaces), *ranks)
