"""Euler character comparison for the scalar support sequence."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

regular = run_path(str(Path(__file__).with_name("mixed-regular.py")))


def multiplicity(r, m):
    fields = 1 + (m + r - 2) // r
    vectors = sum((m + 1 - i * (r - 1)) % r == 0 for i in range((m + 1) // (r - 1) + 1))
    assert fields >= vectors
    return fields - vectors


@cache
def coefficients(r):
    m = ((3 * r - 4) * 62) // 4 - ((r - 2) * (r - 1) // 2 - 1)
    counts = [1] + [0] * m
    for j in range(1, m + 1):
        for _ in range(multiplicity(r, j) + int(2 <= j <= r - 2)):
            for k in range(j, m + 1):
                counts[k] += counts[k - j]
    return counts


def dimension(r, s, w):
    assert (2 * s - w) % 4 == 0
    weight = ((3 * r - 4) * w + (4 - 2 * r) * s) // 4
    minimum_pole = (r - 2) * (r - 1) // 2 - 1
    if weight < minimum_pole:
        return 0
    return coefficients(r)[weight - minimum_pole]


def scalar(smax, wmax):
    # The only negative W is -2 on c_{2,0}. The negative S entries total -6.
    counts = Counter({(0, 0): 1})
    letters = regular["letters"](wmax + 2)
    for e, s, odd, _ in letters:
        if odd:
            counts.subtract(
                Counter(
                    {
                        (i + s, j + e + 1): n
                        for (i, j), n in counts.items()
                        if j + e + 1 <= wmax and i + s <= smax + 6
                    }
                )
            )
    for e, s, odd, _ in letters + [(0, 2, 0, (0, 2))]:
        if not odd:
            for j in range(-2, wmax + 1):
                for i in range(-6, smax + 1):
                    counts[i, j] += counts[i - s, j - e]
    return counts


def compare():
    # The punctured Euler coefficient is zero, since multiplication by dr/r
    # pairs the same S,W with opposite parities.
    smax, wmax = 65, 50
    raw = scalar(smax, wmax)
    total = 0
    for s in range(smax + 1):
        for w in range(-2, wmax + 1, 2):
            if (2 * s - w) % 4:
                continue
            value = 0
            # For r >= 2*wmax+6 the minimum normal pole weight is above
            # (3r-4)*W/4, already an upper bound for the requested weight.
            for r in range(3, 2 * wmax + 6):
                value += (-1) ** (r - 1) * dimension(r, s, w)
            assert value == raw[s, w], (s, w, value, raw[s, w])
            total += 1
    print("Euler comparisons", total)
    print("T h W M3 M4")
    for t, h in [(1, 0), (3, 0), (5, 0), (7, 0), (9, 0), (11, 0), (13, 0), (13, 12)]:
        w = 4 * t - 2 + h
        print(t, h, w, dimension(3, 5 * t, w), dimension(4, 5 * t, w))


if __name__ == "__main__":
    compare()
