"""Kostant branching for the positive Laurent degrees at principal weight 25."""

import json
import sys
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path


@cache
def exterior(n, r):
    if min(n, r) < 0 or r < max(n, 2 * n - 4):
        return Counter()
    if not n:
        return Counter({0: 1}) if r == 0 else Counter()
    out = Counter()
    for k in range(1, n + 1):
        for j in range(1, r // k + 1):
            for i, v in exterior(n - k, r - k * j).items():
                for s in range(-j - 2, j + 3, 2):
                    out[i + k * s] += (-1) ** (k + 1) * v
    assert all(v >= 0 and v % n == 0 for v in out.values())
    return Counter({i: v // n for i, v in out.items() if v})


@cache
def planar(n, r):
    out = exterior(n, r).copy()
    for i, v in exterior(n, r - 1).items():
        out[i + 1] -= v
        out[i - 1] -= v
    out.update(exterior(n, r - 2))
    if n == 1 and r == 2:
        out.update((-2, 0, 2))
    assert all(v >= 0 for v in out.values())
    return +out


def partitions3(size):
    for k in range(size // 3 + 1):
        for j in range(k, (size - k) // 2 + 1):
            yield size - j - k, j, k, 0, 0


@cache
def full(u, c, a):
    out = Counter()
    if min(u, c, a) < 0:
        return out
    for t in partitions3(u + c):
        for i, j in combinations(range(5), 2):
            if i + j - 1 != a or t[i] + t[j] != u:
                continue
            k, mid, h = [s for s in range(5) if s not in (i, j)]
            if t[k] + 2 - k - t[0] == t[mid] + 3 - mid - t[1] == t[h] + 4 - h - t[2]:
                d = t[i] - i - (t[j] + 1 - j)
                out[d] += 1
    return out


@cache
def precise(u, c, a):
    if a == 6 and u == 0:
        assert not full(u, c - 1, a) - full(u, c, a)
        return full(u, c, a) - full(u, c - 1, a)
    assert not (full(u, c, a) & full(u, c - 1, a)), (u, c, a)
    assert not (full(u - 1, c, a - 1) & full(u - 1, c + 1, a - 1)), (u, c, a)
    return full(u, c, a) + full(u - 1, c, a - 1)


def refined(m, b, t=5):
    for n in range(1, m + 1):
        for c in range(m - n + 1):
            u = m - n - c
            r = t + b + c
            a = u + 3 * c - 3 * t + 3 * b
            if a < 0 or a > 6 or r < max(n, 2 * n - 4):
                continue
            q = precise(u, c, a)
            dim = sum(v * (planar(n, r)[d] - planar(n, r)[d + 2]) for d, v in q.items())
            if dim:
                yield (n, u, c, a, r), dim


def match15(path):
    for row in json.loads(Path(path).read_text()):
        for col in row["positive"]:
            actual = list(refined(row["m"], col["b"], 3))
            expected = [(tuple(k), d) for k, d, _ in col["blocks"] if d]
            assert sorted(expected) == sorted(actual)


def bounds(grouped):
    value = 0
    for d in (12, 14, 17):
        m = d - 5
        euler = sum((-1) ** b * v for b, v in enumerate(grouped[str(m)]))
        counts = [sum(v for _, v in refined(m, b)) for b in range(1, 8)]

        correction = sum((-1) ** i * v for i, v in enumerate(counts))
        endpoint = euler + correction
        assert endpoint >= 0
        tail = [
            sum(v for _, v in refined(m + b, b)) for b in range(1, 1 + (25 - m) // 2)
        ]
        answer = endpoint + sum(tail)
        print("relative", d, "Euler", euler, "sheaf dimensions", *counts)
        print("endpoint bound", endpoint, "positive b", *tail, "bound", answer)
        value += answer
    print("absolute degree 17 bound", value)
    return value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) > 2:
        match15(sys.argv[2])
    if len(sys.argv) > 1:
        dimensions = json.loads(Path(sys.argv[1]).read_text())["grouped"]
    else:
        from rows import table

        _, dimensions = table(23, 25)
    assert bounds(dimensions) == 4194300
