"""Frame weights and nonempty test spaces in mixed-low.md."""

from itertools import combinations


def weight(j, r):
    return 4 * j + 2 * r - 4, 4 * j + 3 * r - 4


frames = sorted(sum(p) for n in range(4) for p in combinations([5, 7, 9], n))
for n in range(4):
    values = [h for h in frames if (2 - h) % 4 == n]
    print("exterior count mod 4", n, "frame degrees", *values)
    if n == 1:
        assert 1 not in values
for T, h, n, j, r in (
    (13, 14, 0, 15, 3),
    (11, 5, 1, 8, 10),
    (11, 9, 1, 11, 6),
    (23, 21, 1, 26, 6),
):
    e, s = weight(j, r)
    # Each exterior generator here is c_{2,0} of weights (-3,-3).
    e -= 3 * n
    s -= 3 * n
    assert (e, s) == (4 * T - 4 + h, 5 * T)
    assert h in frames and (2 * s - e) % 4 == n
    print("T h n e S", T, h, n, e, s)
