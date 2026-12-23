"""Check the linear shifts and the lowest admissible pole bounds."""

from fractions import Fraction
from itertools import accumulate
from pathlib import Path
from runpy import run_path

regular = run_path(str(Path(__file__).with_name("mixed-regular.py")))
odd, even, mod = regular["d_odd"], regular["d_even"], regular["MOD"]
assert odd(2, 0) == [(((2, 0), (3, 0)), ((0, 2),), 9)]

checked = 0
for j in range(5):
    for r in range(2, 8):
        shifts = {
            coords[0]: (mon[0], coeff)
            for coords, mon, coeff in even(j, r)
            if len(mon) == 1 and coords[0] != (2, 0)
        }
        for k in range(1, j + 1):
            for d in range(1, k + 2):
                p, s = d + 1, k + 1 - d
                key, coeff = shifts.pop((p, s))
                assert key == (j - k, r + d)
                assert (
                    2 * coeff - 2 * s * (r + d + 1) - p * (2 * sum(key) + 1)
                ) % mod == 0
                checked += 1
        assert not shifts
print("linear moment shifts", checked)


def costs(limit, omit_b):
    values = {}
    # The slopes (k+1)/k already supply one per denominator.
    for k in range(1, limit + 1):
        for d in range(1, k + 2):
            value = k - 1 + int(omit_b and d == 1)
            slope = Fraction(d, k)
            values[slope] = min(values.get(slope, value), value)
    return list(accumulate(sorted(values.values())[:limit]))


def bound(m, h):
    length = (8 * m + 12 - 5 * h) // 8
    return max(
        (
            2 * capacity - 2 * n + 3 + 2 * m - 3 * h // 2
            for n, capacity in enumerate(costs(length, m > 1), 1)
        ),
        default=-1,
    )


for h in (0, 12, 16):
    start = next(m for m in range(1, 20) if bound(m, h) > 0)
    print(
        "h",
        h,
        "first m",
        start,
        "T ceilings",
        *(bound(m, h) for m in range(start, start + 6)),
    )
