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


def lower_changes():
    # A closed j-current change is pulled back with every inverse slot.
    for j in range(9, 14):
        terms = []
        for i in range(j + 1):
            h, w, m = 26 - 2 * j + 2 * i, j - i, 23 - j + i
            assert h + w == m + 3 and m + w == 23
            terms.append((h, w, m, comb(j, i) * Fraction(1, 2) ** i))
        for k in range(j + 1):
            coefficient = sum(
                v * comb(w, k - i) * Fraction(-1, 2) ** (k - i)
                for i, (_, w, _, v) in enumerate(terms[: k + 1])
            )
            assert coefficient == int(k == 0)
        print(
            "eleven: slots, terms, retained h",
            j,
            len(terms),
            [h for h, w, m, _ in terms if m <= 14],
        )
    for h in (1, 3, 5, 7):
        w, m = (29 - h) // 2, (21 + h) // 2
        contributions = []
        for i, j, power in ((0, 3, 0), (4, 1, 2)):
            x, y, p = h + 1 - i, w + 1 - j, m - power
            if x < 0:
                continue
            assert x + y == p + 3 and p + y == 23
            assert (x + i - 1, y + j - 1, p + power) == (h, w, m)
            contributions.append((x, y, p))
        print("twelve: defect h and eleventh inputs h w m", h, contributions)
        assert [x for x, _, _ in contributions] == (
            [h + 1] if h == 1 else [h + 1, h - 3]
        )
    # At n=2, h+w=m+3, w+m=5. The unique low enough partner
    # of the two changed tenth inputs would have forbidden power 1.
    direct = set()
    for j in (7, 8):
        for i in range(j + 1):
            x = 24 - 2 * j + 2 * i
            assert x + 22 - 13 > 7
            for m in range(1, 6):
                w = 5 - m
                h = m + 3 - w
                if x + h - 1 <= 7:
                    direct.add((x, h, w, m))
    assert direct == {(8, 0, 4, 1)}
    print("excluded direct tenth tree x h w m", sorted(direct))
    # All twelve forward choices at six vectors have the same power.
    replacements = [(4 + 2, 12 - 1, 13 + 12, Fraction(-1, 2)) for _ in range(12)]
    assert all((h, w, p) == (6, 11, 25) for h, w, p, _ in replacements)
    assert sum(v for _, _, _, v in replacements) == -6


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
    lower_changes()
    matching()
    flows()
