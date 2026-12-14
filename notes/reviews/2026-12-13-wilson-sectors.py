"""Independent projective convergence census via complementary graph nullities."""

import json
from hashlib import sha256
from pathlib import Path
import numpy as np

BASE = (
    Path(__file__).resolve().parents[2] / "explore/line-defects/4d-cs-crossing/chambers"
)


def nullity(edges, mode, mask):
    parent = {}

    def root(x):
        if x not in parent:
            parent[x] = x
        while parent[x] != x:
            x = parent[x]
        return x

    cycles = 0
    for j, (a, b) in enumerate(edges):
        if mask >> j & 1:
            if a < 2:
                a = 0 if mode == 2 or (mode == 1 and a == 0) else -j - 1
            u, v = root(a), root(b)
            if u == v:
                cycles += 1
            else:
                parent[u] = v
    return cycles


def check(rows, n, weights):
    p, r, m = weights

    def lower(t):
        a, b, c = rows[t]
        return p * a + ((2 * r + 1) * b + (2 * m + 3) * c) // 2 - t.bit_count() + 1

    size = (1 << n) - 1
    degree = lower(size) - 1
    maxima = [degree - lower(size ^ (1 << j)) for j in range(n)]
    assert 0 <= degree < 128 and all(0 <= t < 128 for t in maxima)
    # All possibilities at once on each fixed first coordinate.
    parts = np.indices([v + 1 for v in maxima[1:]], dtype=np.int8).reshape(n - 1, -1)
    totals = parts.sum(axis=0, dtype=np.int16)
    cuts = [
        (lower(t), [j for j in range(n) if t >> j & 1])
        for t in range(1, size)
        if lower(t) > 0
    ]
    count = 0
    digest = sha256()
    for j in range(maxima[0] + 1):
        selected = parts[:, totals == degree - j]
        candidates = np.vstack((np.full(selected.shape[1], j, dtype=np.int8), selected))
        assert candidates.sum(axis=0, dtype=np.int16).max(initial=0) < 128
        for b, subset in cuts:
            keep = candidates[subset, :].sum(axis=0, dtype=np.int8) >= b
            if not keep.all():
                candidates = candidates[:, keep]
        count += candidates.shape[1]
        digest.update(candidates.T.tobytes())
    return dict(degree=degree, total=count, cuts=len(cuts), sha256=digest.hexdigest())


def main():
    src = json.loads((BASE / "resistance.json").read_bytes())
    tgt = json.loads((BASE / "arbitrary-poles/check.json").read_bytes())
    output = []
    for i, (g, t) in enumerate(zip(src, tgt["results"], strict=True)):
        assert i == t["graph"]
        E = g["edges"]
        n = len(E)
        rows = [[nullity(E, k, r) for k in range(3)] for r in range(1 << n)]
        vals = [check(rows, n, a) for a in tgt["powers"]]
        assert [v["total"] for v in vals] == t["monomials"]
        assert [v["sha256"] for v in vals] == t["sha256"]
        output.append(dict(graph=i, cases=vals))
    return dict(
        poles=tgt["powers"],
        graphs=output,
        total=sum(v["total"] for row in output for v in row["cases"]),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
