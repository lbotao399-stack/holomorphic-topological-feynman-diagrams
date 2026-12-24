"""The projected outgoing test for the pure and coupled evaluation errors."""

from collections import Counter
from pathlib import Path


def supports():
    data = Path(__file__).with_name("support.log").read_text().splitlines()
    rows = [tuple(map(int, line.split()[2:])) for line in data if line.startswith("position 5 ")]
    assert len(rows) == 6 and sum(row[-2] for row in rows) == 58
    for q, s, r, before, after in rows:
        assert q + 2*s + 4*r == 26 and after == 0
    print("passive fifth", rows)
    for h in range(5):
        assert h + 1 <= 5
    print("pure and predecessor", 31 - 5, 30 - 5, "sixth", 31 - 6)
    assert 31 - 5 == 2*13 > 30 - 5 == 31 - 6
    assert 27 - 6 == 21 and 23 - 6 == 17
    assert 17 + 5 - 1 == 21 and 21 - 1 + 5 < 26
    print("sixth paired", 17, "spin", 21, "primitive image", 25)


def test_signs():
    # E -> E-dY-GC, R -> R-BY. A final paired source -GD becomes
    # -G(D-dC), and dR' gives -BE' by exchange.
    def add(*expressions):
        c = Counter()
        for expr in expressions:
            c.update(expr)
        return {w: n for w, n in c.items() if n and "BG" not in w}

    dE = {"GD": -1, "GdC": 1}
    dR = {"BE": -1, "BdY": 1}
    assert add(dE, {"GD": 1, "GdC": -1}) == {}
    assert add(dR, {"BE": 1, "BdY": -1, "BGC": -1}) == {}
    assert add(dE, {"GD": 1, "GdC": -1, "JddC": 0}) == {}
    print("paired change", dE, dR)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    supports()
    test_signs()
