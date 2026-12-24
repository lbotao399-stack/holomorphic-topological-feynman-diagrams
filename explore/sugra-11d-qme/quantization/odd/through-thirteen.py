"""Counts, matching and induced changes for the last order-seven test."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

assert __debug__


def data():
    positions = [(13, m) for m in (12, 13, 14)] + [(14, 14), (15, 14)]
    for n, m in positions:
        w = 2 * n - m + 1
        h = m + 4 - w
        d = 5 * n + h - w
        assert h + 2 * w == 2 * n + 5
        if m == 14:
            assert d - 1 == 49 + (w + 1) // 2
        if h == 3:
            assert w == m - 3 + 4
        print(
            "n m h w ordinary-h P input defect",
            n,
            m,
            h,
            w,
            h + 5,
            5 * (m - 3),
            d - 1,
            d,
        )
    for h, i in product((1, 3, 5), range(9)):
        assert h + 2 - i < 9
    assert [(h, i) for h, i in product((1, 3, 5), (0, 4)) if h + 2 - i == 5] == [(3, 0)]
    assert all(x + 2 * (11 - p) - 13 > 6 for x, p in ((11, 0), (17, 1)))
    for m in (12, 13, 14):
        w = 27 - m
        assert m + w == 27
    for w, n in ((13, 12), (15, 13)):
        assert 12 + w - 1 == 2 * n
        print("power 12 n w integrated-h ordinary-h", n, w, 15 - w, 20 - w)
    assert 12 + 1 == 13 and 13 + 1 - 1 == 13  # tree with J_1
    # The two omitted odd positions can only be followed by 0 or 1
    # determinant order. No shift (n,m)=(0,1) or (1,1) is available.
    for n, m in ((12, 13), (13, 13)):
        for dn, dm in ((0, 0), (1, 0), (1, 2), (2, 1)):
            assert n + dn > 13 or m + dm > 14 or (m + dm) % 2
    print("physical counts", *range(1, 14, 2))


def flows():
    module = run_path(str(Path(__file__).with_name("quartic") / "flow.py"))
    add, bracket, flow = (module[key] for key in ("add", "bracket", "flow"))
    a = {(i, f"A{i}"): 1 for i in range(0, 11, 2)}
    full = bracket(a, a)

    def at(w, terms):
        return {(x, y): v for (i, x, y), v in terms.items() if i == w}

    assert at(13, full) == {("A10", "A4"): 2, ("A6", "A8"): 2}
    changes = {}
    for row in ((0, 2), (4,), (6, 8)):
        a, change, differential = flow(a, {(w, f"Z{w}"): 1 for w in row})
        changes = add((1, changes), (1, change))
        full = add((1, full), (2, differential))
        assert full == bracket(a, a)
        if row == (0, 2):
            assert not at(13, change)
        if row == (4,):
            assert at(13, full) == {("A6", "A8"): 2, ("A8", "E"): -2}
        print("square at thirteen after", row, sorted(at(13, full).items()))
    assert not a and not full
    half = Fraction(1, 2)
    assert at(11, changes) == {
        ("A10", "Z2"): 1,
        ("A8", "Z4"): 1,
        ("A6", "Z6"): half,
        ("E", "Z6"): -half,
    }
    assert at(13, changes) == {
        ("A10", "Z4"): 1,
        ("A6", "Z8"): half,
        ("E", "Z8"): -half,
        ("A8", "Z6"): half,
    }
    for w in (11, 13):
        print(
            "change E=d2Z4",
            w,
            sorted((x, y, str(v)) for (x, y), v in at(w, changes).items()),
        )


if __name__ == "__main__":
    data()
    flows()
