"""Tests on the first nonzero toric coefficient at T = 33."""

from collections import defaultdict
from math import comb
from pathlib import Path
from runpy import run_path

previous = run_path(str(Path(__file__).with_name("generic-seventeen.py")))


def main():
    required = defaultdict(set)
    t = 33
    for h in range(1, t // 2):
        for r in range(1, t // 2 + 1):
            for m in range(h + 1, r + 1 - comb(h + 1, 2)):
                v = (2 * m - 3) if h == 1 else 0
                v += (r - m - v) % 2
                degree = t - 2 * r - 2 * h + m - 6
                if h == 1 and r > 2 * m - 1:
                    degree -= 6
                if degree < 3 * v:
                    continue
                if v == 1:
                    rank = previous["repeated"](r, h, m)
                    print("Double root h R m columns=rank", h, r, m, rank)
                if v < 2:
                    v += 2
                if (h, r, m) == (1, 4, 3):
                    previous["cubic"]()
                    degree -= 6
                for s in range((degree - 3 * v) // 3 + 1):
                    if degree - 3 * (s + v) != 1:
                        required[h, r].add(s)

    assert required == {
        (1, 3): {0, 1, 2, 3, 4},
        (1, 4): {0, 1},
        (1, 5): {0, 1, 2},
        (1, 6): {0, 1},
        (1, 7): {0},
        (2, 6): {0, 1},
        (2, 7): {0, 1, 2},
        (2, 8): {0, 1},
        (2, 9): {0},
        (2, 10): {0, 1},
        (2, 11): {0},
        (2, 13): {0},
    }
    print("T=33 possible h R s before vertical ranks")
    for (h, r), counts in sorted(required.items()):
        print(h, r, sorted(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
