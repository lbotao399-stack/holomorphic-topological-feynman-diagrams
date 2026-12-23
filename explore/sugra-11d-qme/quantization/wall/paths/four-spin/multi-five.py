"""Several odd paths in the five-vector equation at determinant nine."""

from itertools import product
from pathlib import Path
from runpy import run_path

assert __debug__
here = Path(__file__).resolve().parent
passive = []
for filename in ("passive.log", "fifth.log"):
    for line in (here / filename).read_text().splitlines():
        row = line.split()
        if len(row) == 7 and row[0] in ("2", "5", "6", "7"):
            e, *mu, dim = map(int, row)
            assert sum(mu) + e == 45
            passive.append((e, mu, dim))
assert len(passive) == 5 + 109 + 14 + 1


def allowed(mu, b, c, s, r):
    n = s + r
    for j in range(1, 6 - n):
        if sum(mu[n : n + j]) > (b + r) * min(3, j) + c * j + s:
            return False
    return True


for b, c, s, r in product(range(6), range(2), range(8), range(4)):
    if 3 * b + 5 * c + 2 * s + 4 * r != 15:
        continue
    if b == 1 and c == 0 or (b == 0 and c == 1 and s >= 3):
        print("single", b, c, s, r)
        continue
    assert b + c in (3, 5) or (b, c, s, r) == (0, 1, 1, 2)
    assert not allowed([9] * 5, b, c, s, r)
    survivors = [(e, d) for e, mu, d in passive if allowed(mu, b, c, s, r)]
    assert all(e == 5 and (b, c, s, r) == (3, 0, 3, 0) for e, d in survivors)
    print(
        "closed test",
        b,
        c,
        s,
        r,
        "types",
        len(survivors),
        "multiplicity",
        sum(d for e, d in survivors),
    )


# Freeze two of the three two-forms. No active test outside five.cpp.
data = run_path(str(here.parent / "coupled-nine" / "five-weights.py"))
target, gen = data["target"], data["gen"]
cases = set()
for w in gen(5)[0]:
    for v in product(*(range(i, j + 1) for i, j in zip(w, w[1:]))):
        for i in range(4):
            u = list(v)
            u[i] -= 1
            if u != sorted(u) or u[0] + u[1] > -10 or u[1] > -4:
                continue
            for d in range(max(-u[0], 18 + u[0] + u[1], 13 + sum(u)), 10):
                cases.add((tuple(u), d))
count = (0, 0, 0)
for v, d in sorted(cases):
    q = -v[0] - v[1]
    m = d - 6 - sum(v)
    assert q >= 10 and d + q >= 18 and 3 <= d <= 9 and m >= 7
    h, k = target(5, v, 1)
    assert target(4, v, 1) == (0, 0)
    if k:
        count = (count[0] + 1, count[1] + h, count[2] + k)
print("active weights, exterior and bracket-kernel multiplicities", *count)
