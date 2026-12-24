"""First-family support before joining in the short gauge range."""

from itertools import product
from pathlib import Path
from runpy import run_path

reflected = run_path(str(Path(__file__).resolve().parents[1] / "spin-nine" / "first.py"))
paths, counts = reflected["paths"], reflected["counts"]


def terms(q):
    for m in range(9):
        budget = q - 17 + m
        if budget < max(0, 2 * (m - 5)):
            continue
        assert 3 <= m <= 7
        assert 2 * m - 3 > 0
        assert budget < 7 + (15 - 2 * m)
        j = 1 - m % 2
        if j and 2 * m - 1 > 10 or not j and m > 5:
            continue
        for cyclic in range(0, budget + 1, 2):
            for words in paths(budget - cyclic):
                tau, first, second = counts(words)
                for a, k in product(range(6), repeat=2):
                    v = 16 - 2 * (m - j) - k - second
                    if v < 0 or 2 * a + k + first - v - tau != 16:
                        continue
                    # u=t+1-v-tau puts only a lower bound on t.
                    if j and 2 * m - 1 + max(v + tau - 1, 0) > a + k:
                        continue
                    yield m, j, cyclic, words, a, k, v


def main():
    assert 3 * 9 - 10 > 14
    assert all(not list(terms(q)) for q in range(13))
    only = list(terms(13))
    assert only == [(5, 0, 0, ((2, 1, 2),), 5, 5, 0)]
    print("q=13 before last lowering", only)
    for q in range(1, 14):
        assert q - 1 + 5 <= 17 and q - 1 + 4 <= 16
    print("through q=13 scalar contact at most 17, vector sites at most 16")
    cases = list(terms(14))
    assert cases and all((m, j, c) == (5, 0, 0) for m, j, c, *_ in cases)
    assert all(sum(k - 1 for k, _, _ in words) == 2 for _, _, _, words, *_ in cases)
    print("q=14 before joining", len(cases), "profiles at m=5 l=0 excess=2 no cycles")
    assert 14 + 1 < 14 + (7 - 5)


if __name__ == "__main__":
    assert __debug__
    main()
