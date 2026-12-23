"""Remaining length enumeration and symmetric-power characters."""
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

src = run_path(str(Path(__file__).with_name("one-image.py")))
series, mult = [src[k] for k in ("series", "mult")]
powers = {4: series(4, 5), 5: series(5, 2), 6: series(6, 1)}


@cache
def product(a, b, w, p):
    if b < 0 or sorted(w, reverse=True) != list(w):
        return 0
    if not p:
        return mult(a, b, w)
    n, j = p[-1], p.count(p[-1])
    value = 0
    for v, multiplicity in powers[n][j].items():
        x = tuple(w[i] - v[i] - i for i in range(4))
        if len(set(x)) != 4:
            continue
        sign = (-1) ** sum(1 for l, t in enumerate(x) for h in x[:l] if h < t)
        y = tuple(t + i for i, t in enumerate(sorted(x, reverse=True)))
        value += sign * multiplicity * product(a, b, y, p[:-j])
    return value


def dimension(a, b, f, z, p):
    return product(a, b, (7 + f, 7, 7, z), p) - product(
        a, b - 1, (7 + f, 7, 7, z + 2), p
    )


expected = [
    (433, [22]),
    (31, [2]),
    (211, [8, 0]),
    (10, [1, 0]),
    (14, [1, 0]),
    (106, [15]),
    (21, [3, 0]),
    (5, [3]),
]
print("length slots f a b derivative radial_by_distinct_degree")
profiles = []
seen = [0] * 6
for k in range(6):
    for p in combinations_with_replacement(range(4, 9), k):
        for f in range(3):
            b = 5 - sum(n - 3 for n in p) - 2 * f
            if b < 0:
                continue
            seen[k] += 1
            length = 4 + k - f - b
            a = (29 - sum(p) + 2 * b + f) // 3
            assert 3 * a + sum(p) - 2 * b - f == 29
            if k < 3:
                continue
            assert (f == 0 or b == 0) and p[0] == 4
            h = dimension(a - 1, b, f, 5, p)
            radial = []
            for m in sorted(set(p)):
                others = list(p)
                others.remove(m)
                r = (m - 2) // 3
                radial.append(
                    dimension(a + 1 + r, b, f, 11 - m + 3 * r, tuple(others))
                )
            print(length, "".join(map(str, p)), f, a, b, h, radial)
            profiles.append((h, radial))
assert profiles == expected
print("profiles_by_slot_count", seen)
assert seen == [3, 9, 8, 5, 2, 1]
