"""Independent Newton multiplicities and exponential test rows on positive jets."""

from collections import Counter
from functools import cache
from itertools import permutations
import json
import subprocess
import sys


def compositions(d, n):
    if n == 1:
        yield (d,)
    else:
        for r in range(d + 1):
            for t in compositions(d - r, n - 1):
                yield (r,) + t


@cache
def jet(r, j):
    # Weights after reversing all signs, for the jth Adams operation.
    full = Counter()
    for monomial in compositions(r, 5):
        for i in range(5):
            full[tuple(j * (v - (h == i)) for h, v in enumerate(monomial))] += 1
    for trace in compositions(r - 1, 5):
        full[tuple(j * x for x in trace)] -= 1
    return tuple(full.items())


@cache
def exterior(q, weight):
    w = sum(weight)
    if q == 0:
        return int(not any(weight))
    if w < q or sum(min(0, x) for x in weight) < -q:
        return 0
    ans = 0
    for j in range(1, q + 1):
        for a in range(1, (w - q) // j + 2):
            if j == q and a * j != w:
                continue
            for e, m in jet(a + 1, j):
                left = tuple(sorted((weight[i] - e[i] for i in range(5)), reverse=True))
                ans += (-1) ** (j - 1) * m * exterior(q - j, left)
    assert ans % q == 0 and ans >= 0
    return ans // q


def dimension(q, current):
    trace = Counter()
    for p in permutations(range(5)):
        sign = (-1) ** sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])
        key = tuple(sorted((2 - (i == 4 and current) + p[i] - i for i in range(5)), reverse=True))
        trace[key] += sign
    return sum(c * exterior(q, w) for w, c in trace.items() if c)


def main():
    degrees = [(5, False), (5, True), (6, True)]
    dimensions = [dimension(*t) for t in degrees]
    assert dimensions == [7, 24, 164]
    assert [dimension(6, False), dimension(7, False), dimension(7, True)] == [74, 280, 358]
    rows = json.loads(subprocess.check_output([sys.argv[1]]))
    assert [r["rank"] for r in rows] == [7, 24, 140]
    assert [r["current"] for r in rows] == [int(t[1]) for t in degrees]
    for row, (q, current), d in zip(rows, degrees, dimensions):
        assert row["arity"] == q
        row["dimension"] = d
        row["rank_in"] = 24 if q == 6 else 0
        row["cohomology"] = d - row["rank_in"] - row["rank"]
        assert row["cohomology"] == 0
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
