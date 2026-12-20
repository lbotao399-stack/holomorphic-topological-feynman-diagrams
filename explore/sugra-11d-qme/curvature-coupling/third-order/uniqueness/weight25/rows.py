"""Independent Laurent row counts without partition enumeration."""

from collections import defaultdict
from itertools import combinations
from math import comb

from euler import add, dual, factor, mul


def powers(n, maximum, z, exterior=False):
    h = [[0] * n for _ in range(maximum + 1)]
    h[0][0] = 1
    for i in z:
        order = range(maximum, 0, -1) if exterior else range(1, maximum + 1)
        for k in order:
            for j, v in enumerate(h[k - 1]):
                h[k][(i + j) % n] += v
    return h


def positive(n, w, z):
    h = powers(n, w // 2 + 4, z)
    steps = []
    for i in range(1, w + 1):
        j = (i + 2) // 2
        odd = i % 2 == 0
        if odd:
            v = add(mul(h[j], dual(h[1])), h[j - 1], -1)
        else:
            v = add(mul(h[j + 1], h[1]), h[j + 2], -1)
        assert min(v) >= 0
        for k in range(1, w // i + 1):
            scale = -1 if odd and k % 2 == 0 else 1
            a = [0] * n
            for r, b in enumerate(v):
                a[(k * r) % n] += scale * b
            steps.append((k * i, k, k * (i % 2), a))
    p = [[] for _ in range(w + 1)]
    p[0] = [(0, 0, h[0])]
    for r in range(1, w + 1):
        counts = defaultdict(lambda: [0] * n)
        for cost, k, wform, v in steps:
            if cost <= r:
                for m, y, data in p[r - cost]:
                    dest = (m + k, y + wform)
                    counts[dest] = add(counts[dest], mul(v, data))
        for (m, y), values in sorted(counts.items()):
            assert all(a >= 0 and a % m == 0 for a in values)
            p[r].append((m, y, [a // m for a in values]))
    return p


def table(n, w):
    assert w % 5 == 0
    assert n > 4 + 3 * w // 5 and n != 5
    assert all(n % i for i in range(2, n))
    seen = set()
    rank = defaultdict(int)
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(k * i % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
        pos = positive(n, w, z)
        exterior = powers(n, 5, z, True)
        coeff = powers(n, w, [-(i + j) for i, j in combinations(z, 2)])
        den = factor(n, z)
        assert not sum(den)
        for j in range(6):
            left = mul(den, exterior[j])
            for b in range(w - 2 * j + 1):
                right = dual(mul(left, coeff[b]))
                for m, y, a in pos[w - 2 * j - b]:
                    assert (w // 5 + y - b) % 2 == 0
                    assert 4 + (m - y) + b + (w // 5 + y - b) // 2 < n
                    rank[m, y, b, 5 - j] += len(orbit) * sum(
                        c * d for c, d in zip(a, right, strict=True)
                    )
    assert len(seen) * n == comb(n, 5)
    rows = defaultdict(lambda: [0] * 6)
    grouped = {str(m): [0] * (w + 1 - m) for m in range(w + 1)}
    for (m, y, b, s), v in rank.items():
        dim, rem = divmod(v, (n - 1) * n**3)
        assert not rem and dim >= 0
        rows[m, y, b][s] = dim
        grouped[str(m)][b] += (-1) ** (s + 1) * dim
    contributions = [
        sum((-1) ** (b + int(m) + 5) * z for b, z in enumerate(values))
        for m, values in grouped.items()
    ]
    from hashlib import sha256

    canonical = "".join(
        " ".join(map(str, (*key, *rows[key]))) + "\n" for key in sorted(rows)
    )
    print("weight", w, "rows", len(rows), "dimensions", len(rows) * 6)
    print("dimension SHA256", sha256(canonical.encode()).hexdigest())
    print("by length", *contributions)
    print("relative Laurent Euler", sum(contributions))
    return rows, grouped


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    import json
    import sys
    from pathlib import Path

    rows, grouped = table(23, 25)
    if sys.argv[1:]:
        reference = json.loads(Path(sys.argv[1]).read_text())
        assert reference["grouped"] == grouped
        assert len(rows) == len(reference["rows"])
        for data in reference["rows"]:
            assert rows[data["n"], data["w"], data["b"]] == data["dimensions"]
