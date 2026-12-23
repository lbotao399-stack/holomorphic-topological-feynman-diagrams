"""Combine signed-degree lower bounds in the normalized Laurent quotient."""

import sys
from collections import Counter
from pathlib import Path


def dimensions():
    # The coefficient has excess 44, four exterior factors and S = 48+2p.
    # c_{3,0} of excess -1 is the only remaining negative-excess letter.
    exterior = Counter({(0, 0, 0): 1})
    for u in range(2, 27):
        for v in range(13):
            e, s = 2 * u + 4 * v - 7, u + 4 * v - 5
            if (u, v) == (2, 0) or e > 45:
                continue
            extra = Counter()
            for (k, w, z), m in exterior.items():
                if k < 4 and w + e <= 45:
                    extra[k + 1, w + e, z + s] += m
            exterior += extra
    # First omit B. At pole one, include every multiplicity of B.
    commuting = Counter({(0, 0, 0): 1})
    for j in range(12):
        for r in range(2, 25):
            e, s = 4 * j + 2 * r - 4, 4 * j + 3 * r - 4
            if (j == 0 and r <= 3) or e > 45:
                continue
            extra = Counter()
            for (k, w, z), m in commuting.items():
                for t in range(1, (45 - w) // e + 1):
                    extra[k + t, w + e * t, z + s * t] += m
            commuting += extra
    sizes = Counter()
    for (k, w, z), m in commuting.items():
        for p in range(1, 17):
            for b in range(1 if p > 1 else 1 + (45 - w) // 2):
                sizes[k + b - p] += (
                    m * exterior[4, 44 - w - 2 * b, 48 + 2 * p - z - 5 * b]
                )
    return +sizes


def merge(path):
    dims = {}
    incoming = {}
    outgoing = {}
    for line in path.read_text().splitlines():
        if not line.startswith("level "):
            continue
        j, n, a, b, gap = map(int, line.split()[1:])
        assert n == a + b + gap and min(a, b, gap) >= 0
        assert dims.setdefault(j, n) == n
        incoming[j] = max(incoming.get(j, 0), a)
        outgoing[j] = max(outgoing.get(j, 0), b)
    assert dims == dimensions()
    assert sorted(dims) == list(range(-6, 8))
    print("degree dimension incoming outgoing remaining")
    for j, n in sorted(dims.items()):
        a, b = incoming[j], outgoing[j]
        print(j, n, a, b, n - a - b)
        assert n == a + b
    print("total", sum(dims.values()), sum(incoming.values()), sum(outgoing.values()))


if __name__ == "__main__":
    merge(Path(sys.argv[1]))
