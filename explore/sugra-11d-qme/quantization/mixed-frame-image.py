"""Ambient support degrees and necessary scalar counts at order seven."""

from itertools import accumulate, combinations

frames = sorted(sum(x) for m in range(4) for x in combinations((5, 7, 9), m))
puncture = {9 - 11 + a for a in (0, 7, 9, 16)}
print("puncture degrees", *sorted(puncture))
for h in frames:
    if h > 9:
        assert 23 - h <= 11 and 22 - h not in puncture
        print("zero from global support", h, 23 - h, 22 - h)
letters = [
    (2 * p + 4 * s - 7, p + 4 * s - 5)
    for p in range(2, 32)
    for s in range(32)
]
least = [0] + list(accumulate(sorted(e for e, _ in letters)[:15]))
print("least exterior excesses", *least)
assert least[13] == 49 and least[15] == 67
others = letters.copy()
others.remove((-3, -3))
for slope, p in ((4, 2), (5, 1)):
    # Normalized pole of count 13 has eleven exterior letters other than x.
    high = sum(sorted((2 * s - slope * e for e, s in others), reverse=True)[:11])
    need = 2 * (58 + 2 * p) - slope * 53
    assert high < need
    print("count 13 slope", slope, "largest", high, "needed at least", need)
remaining = []
for h in frames:
    if h > 9 or not h:
        continue
    # Count zero and one, count 11 at h=7 and count 13 at h=9 are settled.
    for n in range(2, 15):
        if (n + h) % 4 != 2 or least[n] > 40 + h:
            continue
        if (n, h) not in ((11, 7), (13, 9)):
            remaining.append((h, n))
assert remaining == [(5, 5), (5, 9), (7, 3), (7, 7), (9, 5), (9, 9)]
print("before further pole tests (frame, exterior)", remaining)
