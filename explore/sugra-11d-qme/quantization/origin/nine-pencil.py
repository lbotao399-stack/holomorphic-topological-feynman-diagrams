"""Index and scalar tests for order nine on the invertible pencils."""

import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resonances import check


def main():
    frames = {sum(u) for j in range(5) for u in combinations((3, 5, 7, 9), j)}
    t = 15
    cases = set()
    for n in range(2, 7):
        costs = [
            j - 2 for j in range(3, 11) for i in range(j + 1) if (2 * i - j) % n == 0
        ]
        for h in range(9):
            if sum(costs[: h + 1]) > 8:
                break
            a = 6 + 2 * 4 - 9 - h
            if a in frames:
                cases.add((h, a))
    print("T", t, "R", 4, "n", 9, "possible (h,a)", sorted(cases))
    assert cases == {(0, 5), (2, 3)}
    for m in range(1, 5):
        smallest_max = (4 + m - 1) // m
        degree = 15 - 8 + 3 - 2 * m
        bound = 6 if smallest_max == 1 else 12
        assert degree < bound
        print("length", m, "companion degree", degree, "minimum needed", bound)
    for n in (4, 5, 6):
        assert len(set(check(n, 4, 2))) == 1
    assert 2 * (t - 4) == 22
    assert 24 + 3 * 22 == 6 * t
    assert -6 + 1 + 21 - 3 + (44 - 9) == 4 * t - 12
    print("exceptional test pairings", 8 * 28, 8 * 7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
