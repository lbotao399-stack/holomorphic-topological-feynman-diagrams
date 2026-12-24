"""Two metric projections and the three power-seven flows at eleven forms."""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

assert __debug__


def projection():
    def shift(j, w, sign):
        return comb(w, j) * Fraction(sign, 2) ** (w - j) if j <= w else 0

    for j, w in product(range(11, 15), repeat=2):
        assert sum(shift(j, i, 1) * shift(i, w, -1) for i in range(j, w + 1)) == int(
            j == w
        )
    for j in (12, 11):
        row = [shift(j, w, -1) for w in range(11, 15)]
        print("metric projection", j, *row)
        h, m = 29 - 2 * j, 25 - j
        assert (m, h) == ((13, 5) if j == 12 else (14, 7))
        assert m + j - 1 == 24 and h + j == m + 4
        for w in range(j, 15):
            assert 29 - 2 * w + 2 * (w - j) == h
        # Each physical field-strength slot contributes one potential derivative.
        d = 60 + h - j
        print("bulk power, input h w, derivatives input defect", m, h - 1, j, d - 1, d)
        assert (d - 1, d) == ((52, 53) if j == 12 else (55, 56))
        assert d + j == 60 + h
    assert shift(11, 12, -1) == -6


def matching():
    def region(n, m):
        return (n <= 12 and m <= 14) or (n <= 10 and m <= 16)

    assert region(12, 13)
    # All operations are nonnegative shifts in determinant order.
    # At order zero, initialization and the chosen flows allow only m=0.
    shifts = [(n, m) for n, m in product(range(13), range(17)) if n > 0 or m == 0]
    assert [(12 + n, 13 + m) for n, m in shifts if region(12 + n, 13 + m)] == [(12, 13)]
    for n, m in product(range(13), range(17)):
        if region(n, m):
            assert all(region(i, j) for i in range(n + 1) for j in range(m + 1))
    forms = [w for w in range(1, 18, 2) if region((13 + w) // 2, 14)]
    assert forms == [1, 3, 5, 7, 9, 11]
    print("physical counts", *forms)
    w, m = 13, 12
    n, h = (m + w - 1) // 2, m + 3 - w
    assert (n, h + 5, 5 * (m - 3)) == (12, 7, 45)
    print("power-twelve overlap n w h, ordinary h P", n, w, h, h + 5, 5 * (m - 3))
    # After removing powers 1,3,5 the only odd pair comes from powers 7 and 7.
    assert [
        (a, b, l)
        for a, b in product(range(7, 15, 2), repeat=2)
        for l in range(0, 5, 2)
        if a + b + 3 * l == 14
    ] == [(7, 7, 0)]


def flows():
    data = run_path(str(Path(__file__).with_name("quartic") / "flow.py"))
    add, flow, bracket = data["add"], data["flow"], data["bracket"]
    a = {(i, f"A{i}"): 1 for i in range(0, 11, 2)}
    full = bracket(a, a)
    changes = {}

    def at(w, terms):
        return {(x, y): v for (i, x, y), v in terms.items() if i == w}

    def report(label, terms):
        print(label, sorted((x, y, str(v)) for (x, y), v in terms.items()))

    assert at(11, full) == {("A10", "A2"): 2, ("A4", "A8"): 2, ("A6", "A6"): 1}
    report("ordered square at 11", at(11, full))
    for row in ((0, 2), (4,), (6, 8)):
        a, change, differential = flow(a, {(w, f"Z{w}"): 1 for w in row})
        changes = add((1, changes), (1, change))
        full = add((1, full), (2, differential))
        assert full == bracket(a, a)
        report("after " + str(row), at(11, full))
        if row == (4,):
            assert at(11, full) == {("A6", "A6"): 1, ("A6", "E"): -2, ("E", "E"): 1}
        if row == (6, 8):
            assert min(w for w, *_ in change) == 11
    assert not a and not full
    assert at(9, changes) == {
        ("A10", "Z0"): 1,
        ("A8", "Z2"): 1,
        ("A6", "Z4"): 1,
        ("E", "Z4"): Fraction(-1, 2),
    }
    assert at(11, changes) == {
        ("A10", "Z2"): 1,
        ("A8", "Z4"): 1,
        ("A6", "Z6"): Fraction(1, 2),
        ("E", "Z6"): Fraction(-1, 2),
    }
    for w in (9, 11):
        report(f"change at {w}, E=d2Z4", at(w, changes))


if __name__ == "__main__":
    projection()
    matching()
    flows()
