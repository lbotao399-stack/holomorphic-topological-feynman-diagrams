"""Count the ninth projection and check the three power-seven changes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import runpy

assert __debug__


def profiles():
    # Pure slots on which the first operation can act through h=9.
    for h in (6, 8, 10):
        choices = [
            (s, r)
            for r, s in product(range(1, 6), range(12))
            if h + 2 * s + 4 * r == 22 and (h, r) != (6, 1)
        ]
        print("pure h, (s,r)", h, choices)
        for s, r in choices:
            if r == 1:
                assert h in (8, 10)
                assert h == 8 or s + 2 <= 6
            else:
                assert s + r - 1 <= 5
            assert s + r + 2 <= 8
    for h in (5, 7, 9):
        branches = Counter()
        for b, c, s, r in product(range(6), (0, 1), range(9), range(5)):
            if h + 3 * b + 5 * c + 2 * s + 4 * r != 20 or (b + c) % 2 == 0:
                continue
            if h <= 7 and b + c > 1:
                continue
            if h == 5 and (not r or (c and r > 1)):
                continue
            if h == 9:
                row = "paired"
            elif r:
                row = "several"
            elif c:
                row = "quintuple"
            else:
                row = "single"
            branches[row] += 1
            if not r and s + (b + c + 5) // 2 >= 7:
                assert (b, c) in ((1, 0), (0, 1))
                if h == 7:
                    assert (s, b, c) in ((5, 1, 0), (4, 0, 1))
                else:
                    assert (h, s, b) == (9, 4, 1)
        assert branches == {
            5: {"several": 4},
            7: {"several": 4, "quintuple": 1, "single": 1},
            9: {"paired": 7},
        }[h]
        print("spin h and source counts", h, sorted(branches.items()))


def region(m, n):
    return (m <= 14 and n <= 11) or (m <= 16 and n <= 10)


def gravity():
    # The inverse substitution, followed by the actual signed replacement.
    for j in range(7, 13):
        for k in range(j + 1):
            coeff = sum(
                comb(j, i) * comb(j - i, k - i) * Fraction((-1) ** (k - i), 2**k)
                for i in range(k + 1)
            )
            assert coeff == int(k == 0)
        for i in range(j + 1):
            h, w, m = 24 - 2 * j + 2 * i, j - i, 21 - j + i
            assert h + 2 * w == 24 and h + w == m + 3 and m + w == 21
            if j in (7, 8):
                assert h + 3 > 9
                if h - 1 <= 9:
                    assert (j, i) in ((8, 0), (8, 1), (7, 0))
                    print("induced d2, j i multiplicity h w m", j, i, comb(j, i),
                          h - 1, w + 2, m)
    for w in range(9, 14):
        h = 27 - 2 * w
        assert h + 2 * (w - 9) == 9
        print("projection w h coefficient", w, h, comb(w, 9) * Fraction(-1, 2)**(w - 9))
    for m, n in product(range(18), range(14)):
        if region(m, n):
            assert all(region(i, j) for i in range(m + 1) for j in range(n + 1))
    assert [(w, (13 + w) // 2) for w in range(1, 19, 2)
            if region(14, (13 + w) // 2)] == [(1, 7), (3, 8), (5, 9), (7, 10), (9, 11)]
    for m in (13, 14):
        w = 23 - m
        h = m + 3 - w
        assert h + 2 * w == 26
        print("eleventh input h w m, projected multiplicity", h, w, m, comb(w, 9))
    assert (5 * 11 + 8 - 9, 5 * 11 + 9 - 9) == (54, 55)
    print("power 14 derivatives at count nine", 54, 55)


def flows():
    # Compare unaggregated orderings of the interactions with the integrated velocities.
    rules = runpy.run_path(str(Path(__file__).with_name("quartic") / "flow.py"))
    add, change = rules["add"], rules["flow"]
    a = {(w, f"A{w}"): 1 for w in range(0, 11, 2)}
    pairs = Counter((9, *sorted((p, q))) for (i, p), (j, q) in product(a, a)
                    if i + j == 10)
    assert pairs == {(9, "A0", "A10"): 2, (9, "A2", "A8"): 2, (9, "A4", "A6"): 2}
    scale = -1 / (Fraction(-1, 6) * 2**32)
    assert scale == Fraction(3, 2**31)
    print("pair coefficient times pi^20", scale, sorted(pairs))
    correction = {}
    for row in ((0, 2), (4,), (6, 8)):
        a, velocity, derivative = change(a, {(w, f"Z{w}"): 1 for w in row})
        correction = add((1, correction), (1, velocity))
        diff = {key: val for key, val in derivative.items() if key[0] == 9}
        pairs = add((1, pairs), (2, diff))
        print("flow", row, "first changed count", min(k[0] for k in velocity),
              "remaining pairs at nine", sorted((k, str(v)) for k, v in pairs.items()))
        if row == (0, 2):
            assert pairs == {(9, "A4", "A6"): 2, (9, "A6", "D"): -2}
        else:
            assert pairs == {}
    assert not a
    assert {k: v for k, v in correction.items() if k[0] == 9} == {
        (9, "A8", "Z2"): 1,
        (9, "A10", "Z0"): 1,
        (9, "A6", "Z4"): 1,
        (9, "E", "Z4"): Fraction(-1, 2),
    }
    print("ninth correction", sorted((k, str(v)) for k, v in correction.items() if k[0] == 9))


if __name__ == "__main__":
    profiles()
    gravity()
    flows()
